"""Test the split_by_ocm script."""
import pandas as pd
import pytest
from workflow_glue.split_by_ocm import argparser, main

LOOKUP = (
    "AAAAAAAAAAAAAAAA,OB1\n"
    "CCCCCCCCCCCCCCCC,OB1\n"
    "GGGGGGGGGGGGGGGG,OB2\n"
    "TTTTTTTTTTTTTTTT,OB3\n"
)


@pytest.fixture
def lookup(tmp_path):
    """Write the barcode to OCM barcode set lookup."""
    path = tmp_path / "lookup.csv"
    path.write_text(LOOKUP)
    return path


def test_split_counts(tmp_path, lookup):
    """Test counts are aggregated across files and split by barcode set."""
    counts_dir = tmp_path / "counts"
    counts_dir.mkdir()
    (counts_dir / "1.tsv").write_text(
        "barcode\tcount\n"
        "AAAAAAAAAAAAAAAA\t5\n"
        "GGGGGGGGGGGGGGGG\t2\n"
        "ACGTACGTACGTACGT\t9\n")
    (counts_dir / "2.tsv").write_text(
        "barcode\tcount\n"
        "AAAAAAAAAAAAAAAA\t1\n"
        "CCCCCCCCCCCCCCCC\t3\n")
    out = tmp_path / "out"

    main(argparser().parse_args(
        ["counts", str(lookup), str(out), str(counts_dir)]))

    assert sorted(p.name for p in out.iterdir()) == ["OB1.tsv", "OB2.tsv"]
    ob1 = pd.read_csv(out / "OB1.tsv", sep="\t")
    assert dict(zip(ob1["barcode"], ob1["count"])) == {
        "AAAAAAAAAAAAAAAA": 6, "CCCCCCCCCCCCCCCC": 3}
    ob2 = pd.read_csv(out / "OB2.tsv", sep="\t")
    assert dict(zip(ob2["barcode"], ob2["count"])) == {"GGGGGGGGGGGGGGGG": 2}


def test_split_tags(tmp_path, lookup):
    """Test reads are split by the barcode set of the corrected barcode."""
    tags = tmp_path / "tags.tsv"
    tags.write_text(
        "read_id\tCR\tCB\n"
        "r1\tAAAAAAAAAAAAAAAT\tAAAAAAAAAAAAAAAA\n"
        "r2\tGGGGGGGGGGGGGGGG\tGGGGGGGGGGGGGGGG\n"
        "r3\tCCCCCCCCCCCCCCCC\tCCCCCCCCCCCCCCCC\n"
        "r4\tACGTACGTACGTACGT\tACGTACGTACGTACGT\n")
    out = tmp_path / "out"

    # a chunk size smaller than the input checks appending across chunks
    main(argparser().parse_args(
        ["tags", str(lookup), str(out), str(tags), "--chunksize", "2"]))

    assert sorted(p.name for p in out.iterdir()) == ["OB1.tsv.zst", "OB2.tsv.zst"]
    ob1 = pd.read_csv(out / "OB1.tsv.zst", sep="\t")
    assert ob1["read_id"].tolist() == ["r1", "r3"]
    assert list(ob1.columns) == ["read_id", "CR", "CB"]
    ob2 = pd.read_csv(out / "OB2.tsv.zst", sep="\t")
    assert ob2["read_id"].tolist() == ["r2"]


def test_split_tags_without_corrected_barcodes(tmp_path, lookup):
    """Test a chunk with no corrected barcodes writes no files."""
    tags = tmp_path / "tags.tsv"
    tags.write_text("read_id\tCB\nr1\t-\n")
    out = tmp_path / "out"
    main(argparser().parse_args(["tags", str(lookup), str(out), str(tags)]))
    assert list(out.iterdir()) == []


def test_split_counts_without_known_barcodes(tmp_path, lookup):
    """Test it is an error when no barcode belongs to a barcode set."""
    counts_dir = tmp_path / "counts"
    counts_dir.mkdir()
    (counts_dir / "1.tsv").write_text("barcode\tcount\nACGTACGTACGTACGT\t9\n")
    args = argparser().parse_args(
        ["counts", str(lookup), str(tmp_path / "out"), str(counts_dir)])
    with pytest.raises(ValueError, match="OCM barcode set"):
        main(args)
