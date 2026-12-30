"""Test the parse_kit_metadata script."""
import pandas as pd
import pytest
from workflow_glue.parse_kit_metadata import argparser, main


@pytest.mark.parametrize(
    "kit_config, kit, expected_multiplex",
    [
        # Kit config without a multiplex column
        (
            "kit,barcode_length,umi_length,bc_long_list\n"
            "3prime:v4,16,12,list.txt.gz\n",
            "3prime:v4",
            "",
        ),
        # Kit config with an empty multiplex value
        (
            "kit,barcode_length,umi_length,bc_long_list,multiplex\n"
            "3prime:v4,16,12,list.txt.gz,\n",
            "3prime:v4",
            "",
        ),
        # Kit config with a multiplex value
        (
            "kit,barcode_length,umi_length,bc_long_list,multiplex\n"
            "3prime:v4-ocm,16,12,list.csv.gz,ocm\n",
            "3prime:v4-ocm",
            "ocm",
        ),
    ]
)
def test_multiplex_column(tmp_path, kit_config, kit, expected_multiplex):
    """Test that the multiplex column is always present in the output."""
    kit_config_path = tmp_path / "kit_config.csv"
    kit_config_path.write_text(kit_config)
    sample_ids = tmp_path / "sample_ids"
    sample_ids.write_text("sample1\n")
    output = tmp_path / "merged.csv"

    args = argparser().parse_args([
        "from_cli",
        "--kit_config", str(kit_config_path),
        "--sample_ids", str(sample_ids),
        "--output", str(output),
        "--kit", kit,
        "--expected_cells", "1000",
    ])
    main(args)

    merged = pd.read_csv(output, keep_default_na=False)
    assert merged.loc[0, "multiplex"] == expected_multiplex
    assert merged.loc[0, "kit_name"] == "3prime"
