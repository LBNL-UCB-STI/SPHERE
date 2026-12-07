import pandas as pd
import pytest
import shapely
import yaml

from sphere import hia
from sphere.cli import derive_settings_from_pilates_cli, main

BLOCKS = ["060750101001000", "060750102001000"]


def write_concentrations(path, scale=1.0, shift=0.0):
    pd.DataFrame({
        "aermod_cell_id": [1, 2],
        "TotalPM25": [2.0 * scale, 4.0 * scale],
        "NO2": [5.0 * scale, 8.0 * scale],
        "BC": [0.1 * scale, 0.2 * scale],
        "geometry": [shapely.to_wkb(shapely.box(x + shift, 0, x + shift + 100, 100)) for x in (0, 100)],
    }).to_parquet(path)  # fmt: skip


@pytest.fixture
def bridge(tmp_path):
    pd.DataFrame({
        "person_id": range(6), "household_id": [10, 10, 10, 20, 20, 30],
        "age": [40, 8, 101, 70, 30, 50], "sex": [1, 2, 1, 2, 1, 2],
        "aermod_cell_id": [1, 1, 1, 2, 2, 2],
    }).to_parquet(tmp_path / "population.parquet")  # fmt: skip
    households = pd.DataFrame(
        {
            "block_id": [int(b) for b in BLOCKS] + [60870101001000]
        },  # no leading zero, Santa Cruz
        index=pd.Index([10, 20, 30], name="household_id"),
    )
    households.to_hdf(tmp_path / "urbansim.h5", key="/2018/households")
    method, rows = hia.load_method(), {}
    for run in method["runs"]:
        areas = {
            "tract": [b[:11] for b in BLOCKS],
            "county": ["06075"],
            "state": ["06"],
        }
        for geoid in areas[run["geolevl"]]:
            for _, _, age in method["age_groups"][run["ages"]]:
                rows[geoid, age, run["outcome"], run["source"]] = {
                    "geoid": geoid, "geolevl": run["geolevl"], "age_grp": age, "sex_grp": "Both",
                    "race_grp": "Total", "otcm_nm": run["outcome"], "year": "2019",
                    "source": run["source"], "mx": 0.01, "mx_lower": 0.008, "mx_upper": 0.012,
                    "q_flag": 0,
                }  # fmt: skip
    pd.DataFrame(rows.values()).to_csv(tmp_path / "outcomes.csv", index=False)
    write_concentrations(tmp_path / "current.parquet")
    write_concentrations(tmp_path / "reference.parquet", scale=2)
    return {
        "run": {"region": "sfbay", "start_year": 2018, "output_run_name": "test"},
        "sphere": {
            "n_sim": 20,
            "output_dir": str(tmp_path / "output"),
            "inputs": {
                "concentrations": str(tmp_path / "current.parquet"),
                "population": str(tmp_path / "population.parquet"),
                "urbansim_h5": str(tmp_path / "urbansim.h5"),
                "baseline_outcomes": str(tmp_path / "outcomes.csv"),
                "reference_concentrations": str(tmp_path / "reference.parquet"),
            },
        },
    }


def run(tmp_path, bridge):
    (tmp_path / "bridge.yaml").write_text(yaml.safe_dump(bridge))
    settings = str(tmp_path / "settings.yaml")
    derive_settings_from_pilates_cli(
        ["--pilates-settings", str(tmp_path / "bridge.yaml"), "--output", settings]
    )
    main(["run", "--config", settings])
    manifest = yaml.safe_load((tmp_path / "output/sphere_manifest.yaml").read_text())
    return manifest, pd.read_csv(tmp_path / "output/totals_all.csv")


def test_pilates_run_with_reference(tmp_path, bridge):
    manifest, totals = run(tmp_path, bridge)
    assert manifest["population"] | {"weights": ""} == {
        "people_read": 6, "outside_grid": 0, "outside_bay_area": 1,
        "older_than_99_excluded": 1, "people_used": 4, "weights": "",
    }  # fmt: skip
    assert manifest["outcome_runs_without_results"] == []
    points = totals.set_index(["comparison", "run_id", "pollutant"]).y_central_pt
    assert (points["counterfactual_vs_current"] > 0).all()
    assert (points["reference_vs_current"] < 0).all()  # cleaner than the reference

    # By hand: adults aged 40 (cell 1), 70 and 30 (cell 2), PM2.5 relative risk 1.03 per 5
    expected = 0.01 * ((1 - 1.03 ** (-2 / 5)) + 2 * (1 - 1.03 ** (-4 / 5)))
    assert points["counterfactual_vs_current", "run_02", "PM25"] == pytest.approx(
        expected
    )


def test_pilates_run_without_reference(tmp_path, bridge):
    bridge["sphere"]["inputs"]["reference_concentrations"] = None
    manifest, totals = run(tmp_path, bridge)
    assert manifest["comparisons"] == ["counterfactual_vs_current"]
    assert set(totals.analysis) == {"burden"}


def test_reference_with_same_ids_on_another_grid_is_rejected(tmp_path, bridge):
    write_concentrations(tmp_path / "reference.parquet", shift=100)
    with pytest.raises(ValueError, match="different grid"):
        run(tmp_path, bridge)


def test_failed_rerun_does_not_leave_an_old_manifest(tmp_path, bridge, monkeypatch):
    run(tmp_path, bridge)

    def fail(*args, **kwargs):
        raise RuntimeError("stopped")

    monkeypatch.setattr(hia, "run_comparisons", fail)
    with pytest.raises(RuntimeError, match="stopped"):
        run(tmp_path, bridge)
    assert not (tmp_path / "output/sphere_manifest.yaml").exists()


@pytest.mark.parametrize(
    ("section", "key", "value", "message"),
    [
        ("run", "region", "seattle", "Bay Area only"),
        ("sphere", "analysis_geo", "county", "analysis_geo"),
        ("sphere", "typo", 1, "unknown"),
    ],
)
def test_bad_settings_stop_before_running(
    tmp_path, bridge, section, key, value, message
):
    bridge[section][key] = value
    with pytest.raises(ValueError, match=message):
        run(tmp_path, bridge)


def test_blocks_outside_the_2010_census_stop_the_run(tmp_path, bridge):
    households = pd.read_hdf(tmp_path / "urbansim.h5", "/2018/households")
    households.loc[10, "block_id"] = 60759999991000
    households.to_hdf(tmp_path / "urbansim.h5", key="/2018/households")
    with pytest.raises(ValueError, match="not in the 2010 census"):
        run(tmp_path, bridge)


def test_people_without_a_concentration_stop_the_run(tmp_path, bridge):
    people = pd.read_parquet(tmp_path / "population.parquet")
    people.loc[0, "aermod_cell_id"] = 99
    people.to_parquet(tmp_path / "population.parquet")
    with pytest.raises(ValueError, match="no concentration"):
        run(tmp_path, bridge)
