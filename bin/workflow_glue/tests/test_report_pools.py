"""Test the pool handling in report.py."""
import pandas as pd
from workflow_glue.report import pool_level_df, pool_members


def _survival(samples):
    """Make survival rows; OCM samples have a pool_reads row."""
    rows = []
    for sample, value, is_ocm in samples:
        stats = ["full_length"] + (["pool_reads"] if is_ocm else [])
        rows.extend(
            dict(statistic=stat, count=value, sample_id=sample) for stat in stats)
    return pd.DataFrame(rows).set_index("statistic")


SURVIVAL = _survival([
    ("Pool_OB2", 1, True), ("Pool_OB1", 1, True), ("Pool_2_OB1", 2, True),
    ("Plain", 3, False), ("Pool_OB_extra", 4, False)])


def test_pool_members_matches_exactly():
    """Check a pool does not pick up samples of a similarly named pool."""
    assert pool_members(SURVIVAL, "Pool") == ["Pool_OB1", "Pool_OB2"]
    assert pool_members(SURVIVAL, "Pool_2") == ["Pool_2_OB1"]
    assert pool_members(SURVIVAL, "Plain") == []


def test_pool_level_df_keeps_other_samples():
    """Check OCM samples are replaced by their pool and others are kept."""
    df = pool_level_df(SURVIVAL, ["Plain", "Pool", "Pool_2"])
    full_length = df.loc["full_length"].set_index("sample_id")["count"]
    assert full_length.to_dict() == {
        "Plain": 3, "Pool_OB_extra": 4, "Pool": 1, "Pool_2": 2}


def test_pool_level_df_without_pools():
    """Check there is no error when no sample belongs to a pool."""
    survival = _survival([("Plain", 3, False)])
    assert pool_level_df(survival, ["Plain"]).equals(survival)
