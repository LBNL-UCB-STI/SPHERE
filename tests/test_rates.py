import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.append(str(Path(__file__).parent / "parity"))
from make_raw_rates import main as make_raw_rates

from sphere import rates
from sphere.geography import county_neighbors


@pytest.fixture(scope="module")
def raw(tmp_path_factory):
    root = tmp_path_factory.mktemp("rates")
    make_raw_rates(root)
    return root


def test_rates_match_r(raw):
    output = raw / "all_baseline_outcomes.csv"
    rates.build_rates(raw / rates.RAW, raw / rates.SEER, output)
    expected, actual = (
        pd.read_csv(path, dtype={"geoid": str, "year": str}, low_memory=False)
        .sort_values(rates.KEY)
        .reset_index(drop=True)
        for path in (Path(__file__).parent / "parity/rates.csv.gz", output)
    )
    assert set(expected.q_flag) == {0, 1, 2, 3}
    for source in (
        "nearest counties",
        "California rate",
        "midpoint",
        "California, same age",
    ):
        assert expected.impute_src.str.contains(source).any(), source
    # R also labels cells it could not impute. They have q_flag 3 and no rate.
    r_only = expected.impute_src.str.contains("not imputed", na=False)
    assert expected.q_flag[r_only].eq(3).all()
    same = [c for c in expected if c != "impute_src"]
    pd.testing.assert_frame_equal(
        actual[same], expected[same], check_dtype=False, rtol=1e-9
    )
    pd.testing.assert_series_equal(
        actual.impute_src[~r_only], expected.impute_src[~r_only]
    )


def test_wrong_tracts_and_incomplete_exports_are_rejected(raw):
    table = rates.usaleep(raw / rates.RAW)
    with pytest.raises(ValueError, match="not a 2010 Bay Area tract"):
        rates.check(table.assign(geoid="06001999999"), "USALEEP")
    path = raw / rates.RAW / "ihd_mortality_county_2019_CDC_age.csv"
    original = path.read_text()
    path.write_text("\n".join(original.splitlines()[:50]))
    try:
        with pytest.raises(ValueError, match="all 58"):
            rates.wonder_heart_disease(raw / rates.RAW)
    finally:
        path.write_text(original)


def test_nearest_counties():
    nearest = county_neighbors().groupby("geoid").nb_geoid.first()
    assert len(nearest) == 58
    # Census counties include ocean, so San Francisco's centroid is closest to Marin's.
    assert nearest["06075"] == "06041"
