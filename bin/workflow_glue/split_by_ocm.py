#!/usr/bin/env python
"""Split barcode counts and read tags by On-Chip Multiplexing (OCM) barcode set.

Each OCM barcode set (OB1 to OB4) is a distinct subset of the 10x barcode
whitelist. The lookup file maps each barcode to its set (`barcode,OB`, no header).
"""
import collections
from pathlib import Path

import pandas as pd

from .util import get_named_logger, wf_parser  # noqa: ABS101

logger = get_named_logger("SplitOCM")


def argparser():
    """Create argument parser."""
    parser = wf_parser("split_by_ocm")
    parent_parser = wf_parser("split_by_ocm_parent")

    parent_parser.add_argument(
        "lookup", type=Path,
        help="CSV file without header mapping each barcode to its OCM barcode "
             "set: barcode,OB")
    parent_parser.add_argument(
        "output_dir", type=Path,
        help="Output directory. One file per OCM barcode set present in the "
             "input is written, named after the set (e.g. OB1.tsv).")

    subparsers = parser.add_subparsers(help="commands", dest="cmd")

    parser_counts = subparsers.add_parser(
        "counts", help="Split barcode counts by OCM barcode set",
        parents=[parent_parser])
    parser_counts.add_argument(
        "input", type=Path,
        help="Directory of TSV files with columns 'barcode' and 'count'.")

    parser_tags = subparsers.add_parser(
        "tags", help="Split read tags by OCM barcode set",
        parents=[parent_parser])
    parser_tags.add_argument(
        "input", type=Path,
        help="Read tags TSV file (optionally zstd compressed) with a 'CB' column.")
    parser_tags.add_argument(
        "--chunksize", type=int, default=500000,
        help="Process the tags in chunks no larger than this.")

    return parser


def load_lookup(path):
    """Load the barcode to OCM barcode set lookup as a Series."""
    lookup = pd.read_csv(
        path, header=None, names=["barcode", "ob"], dtype=str)
    return lookup.set_index("barcode")["ob"]


def split_counts(lookup, input_dir, output_dir):
    """Split barcode counts by OCM barcode set."""
    counts = collections.Counter()
    for fname in sorted(Path(input_dir).iterdir()):
        df = pd.read_csv(
            fname, sep="\t", dtype={"barcode": str, "count": int})
        counts.update(dict(zip(df["barcode"], df["count"])))

    df = pd.DataFrame(counts.most_common(), columns=["barcode", "count"])
    df["ob"] = df["barcode"].map(lookup)
    n_unknown = int(df["ob"].isna().sum())
    if n_unknown:
        logger.warning(
            f"Dropping {n_unknown} barcodes that are not in the OCM lookup.")
    df = df.dropna(subset=["ob"])
    if df.empty:
        raise ValueError(
            "No high quality barcodes are in any OCM barcode set. "
            "Check that the kit is correct for this sample.")

    output_dir.mkdir(parents=True, exist_ok=True)
    for ob, group in df.groupby("ob"):
        logger.info(f"{ob}: {len(group)} barcodes.")
        group[["barcode", "count"]].to_csv(
            output_dir / f"{ob}.tsv", sep="\t", index=False)


def split_tags(lookup, input_tags, output_dir, chunksize=500000):
    """Split read tags by the OCM barcode set of their corrected barcode."""
    output_dir.mkdir(parents=True, exist_ok=True)
    seen = set()
    n_dropped = 0
    for chunk in pd.read_csv(input_tags, sep="\t", chunksize=chunksize, dtype=str):
        chunk["ob"] = chunk["CB"].map(lookup)
        n_dropped += int(chunk["ob"].isna().sum())
        chunk = chunk.dropna(subset=["ob"])
        for ob, group in chunk.groupby("ob"):
            group.drop(columns="ob").to_csv(
                output_dir / f"{ob}.tsv.zst", sep="\t", index=False,
                mode="a" if ob in seen else "w",
                header=ob not in seen,
                compression="zstd")
            seen.add(ob)
    if n_dropped:
        logger.warning(
            f"Dropped {n_dropped} reads without a corrected barcode.")
    logger.info(f"Wrote tags for: {sorted(seen)}")


def main(args):
    """Run entry point."""
    lookup = load_lookup(args.lookup)
    if args.cmd == "counts":
        split_counts(lookup, args.input, args.output_dir)
    elif args.cmd == "tags":
        split_tags(lookup, args.input, args.output_dir, args.chunksize)
