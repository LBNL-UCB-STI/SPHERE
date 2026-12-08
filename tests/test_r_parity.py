"""Python results must equal SPHERE_R's, given the same random draws."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sphere import hia
from sphere.standalone import load_prep

REFERENCE = Path(__file__).parent / "parity/reference"
COMPARISONS = [
    ("counterfactual", "baseline"),
    ("counterfactual", "future"),
    ("baseline", "future"),
]
RUNS = [
    *hia.load_method()["runs"],
    {"run_id": "strat_county", "outcome": "Lung cancer mortality", "source": "IHME",
     "geolevl": "county", "ages": "IHME", "strata": ["sex_grp", "race_grp"], "q_flags": [0],
     "label": "stratified"},
    {"run_id": "strat_imputed", "outcome": "Ischemic heart disease mortality",
     "source": "CDC Wonder", "geolevl": "county", "ages": "CDC Wonder", "strata": ["race_grp"],
     "q_flags": [0, 1, 2], "label": "stratified, imputed"},
]  # fmt: skip


@pytest.fixture(scope="module")
def r_draws():
    table = pd.read_parquet(REFERENCE / "draws.parquet").set_index(
        ["run_id", "rr_key", "rate_key"]
    )

    def draws(run_id, rr_key, rate_keys, draw_keys, n_sim, seed):
        selected = table.loc[run_id].loc[rr_key]
        z = selected.loc[rate_keys].to_numpy()
        # Rates share a draw in Python exactly when they do in R.
        assert len(np.unique(draw_keys)) == len(np.unique(z, axis=0))
        assert len(np.unique(draw_keys)) == len(
            {(k, v[0]) for k, v in zip(draw_keys, z)}
        )
        return selected.loc["beta"].to_numpy(), z

    return draws


def run(output, **options):
    people, exposures = load_prep(REFERENCE / "prep")
    outcomes = hia.read_outcomes(REFERENCE / "all_baseline_outcomes.csv.gz")
    return hia.run_comparisons(
        people, exposures, COMPARISONS, outcomes, output, runs=RUNS, **options
    )


def test_every_result_table_matches_r(tmp_path, r_draws):
    run(tmp_path, n_sim=50, draws=r_draws)
    keys = {
        "totals": [], "by_age": ["age_grp"], "by_geo": ["geoid"], "by_county": ["county"],
        "by_rate_geo": ["rate_geoid"], "by_race": ["race_grp"], "by_sex": ["sex_grp"],
        "cells_long": ["geoid", "age_grp", "sex_grp", "race_grp"],
    }  # fmt: skip
    for reference, test in COMPARISONS:
        folder = Path(f"{reference}_vs_{test}/Passenger")
        expected_files = {
            p.name.removesuffix(".csv.gz") for p in (REFERENCE / folder).iterdir()
        }
        assert (
            expected_files
            == set(keys)
            == {p.stem for p in (tmp_path / folder).iterdir()}
        )
        for name, key in keys.items():
            text = dict.fromkeys(
                ["geoid", "county", "tract", "rate_geoid", "q_flags"], str
            )
            r, python = (
                pd.read_csv(path, dtype=text)
                .set_index(["run_id", "pollutant", *key])
                .sort_index()
                for path in (
                    REFERENCE / folder / f"{name}.csv.gz",
                    tmp_path / folder / f"{name}.csv",
                )
            )
            assert r.index.is_unique and set(r) == set(python)
            # R writes 15 significant digits; 1e-12 covers sums that cancel to zero.
            pd.testing.assert_frame_equal(
                python[r.columns], r, check_dtype=False, rtol=1e-9, atol=1e-12
            )


def test_own_draws_agree_with_point_estimates_and_r_spread(tmp_path, r_draws):
    r = run(tmp_path / "r", n_sim=50, draws=r_draws)
    python = run(tmp_path / "python", n_sim=4000)
    np.testing.assert_allclose(python.y_central_pt, r.y_central_pt, rtol=1e-12)
    spread = (python.y_upper - python.y_lower) / 3.92
    # The median of 50 R simulations has a standard error near 1.25 * spread / sqrt(50).
    assert (
        (python.y_central - r.y_central).abs() < 5 * 1.25 * spread / np.sqrt(50)
    ).all()


def test_block_results_add_up_to_tract_totals(tmp_path):
    tract = run(tmp_path / "tract", n_sim=20)
    block = run(tmp_path / "block", n_sim=20, analysis_geo="block")
    np.testing.assert_allclose(block.y_central, tract.y_central, rtol=1e-9)
