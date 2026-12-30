"""Test combine_results.py."""
import json
from types import SimpleNamespace

from workflow_glue.combine_results import main
from workflow_glue.models.common import SampleType
from workflow_glue.models.custom import SCResultsContents, SCSample, UmapResults


def test_samples_are_sorted_by_alias(tmp_path):
    """Check samples are written in alias order regardless of input order."""
    inputs = tmp_path / "jsons"
    inputs.mkdir()
    for i, alias in enumerate(["PoolA_OB3", "PoolA_OB1", "PoolA_OB4", "PoolA_OB2"]):
        SCSample(
            alias=alias, barcode=None, sample_type=SampleType.test_sample,
            sample_pass=None, sample_checks=[],
            results=SCResultsContents(umap=UmapResults(
                gene_status="OK", gene_umap_file_names=None,
                transcript_status="OK", transcript_umap_file_names=None)),
            config=None,
        ).to_json(inputs / f"sample_{i}.json")
    out = tmp_path / "results.json"
    main(SimpleNamespace(inputs=inputs, results_output=out))
    aliases = [s["alias"] for s in json.loads(out.read_text())["samples"]]
    assert aliases == ["PoolA_OB1", "PoolA_OB2", "PoolA_OB3", "PoolA_OB4"]
