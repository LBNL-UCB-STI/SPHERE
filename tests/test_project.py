import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
import yaml

from sphere.app import GRAY, age_limits, color_scale
from sphere.cli import main
from sphere.exposure import POPULATION, prepare
from sphere.geography import BOUNDARIES
from sphere.hia import load_method

X, Y = 550_000, 4_180_000  # UTM 10N


@pytest.fixture
def project(tmp_path, monkeypatch):
    """Two 1 km land blocks, then a water block, on a grid of 500 m cells."""
    monkeypatch.chdir(tmp_path)
    for path in (BOUNDARIES, POPULATION):
        path.parent.mkdir(parents=True)
    blocks = gpd.GeoDataFrame(
        {"GEOID": ["060750101001000", "060750102001000", "060750102000001"],
         "water_only": [False, False, True]},
        geometry=shapely.box(X + np.arange(3) * 1000, Y, X + 1000 + np.arange(3) * 1000, Y + 1000),
        crs=26910,
    )  # fmt: skip
    blocks.to_crs(4269).to_file(BOUNDARIES, layer="blocks")
    # In each block, 200 m into the water, 900 m into the water, and off the grid
    east = X + np.array([250, 1750, 2200, 2900, 250])
    homes = gpd.points_from_xy(east, Y + np.array([250, 250, 250, 250, 990]), crs=26910)
    homes = homes.to_crs(4269)
    pd.DataFrame({
        "person_id": [5, 4, 3, 2, 1], "household_id": 1, "age": 40, "sex": 1,
        "hispanic": [1, 0, 0, 0, 0], "race_id": [1, 6, 9, 1, 1],
        "home_x": homes.x, "home_y": homes.y,
    }).to_csv(POPULATION, index=False)  # fmt: skip
    west = X + np.arange(6) * 500
    for scenario, scale in (("baseline", 1.0), ("future", 0.5)):
        folder = tmp_path / "data/raw/exposure_data/demo" / scenario
        folder.mkdir(parents=True)
        pd.DataFrame({
            "aermod_cell_id": range(6), "TotalPM25": np.arange(1.0, 7) * scale, "NO2": 1.0,
            "BC": 1.0, "geometry": shapely.to_wkb(shapely.box(west, Y, west + 500, Y + 500)),
        }).to_parquet(folder / "Passenger_concentrations.parquet")  # fmt: skip
    (tmp_path / "config/projects").mkdir(parents=True)
    settings = {"comparisons": [["counterfactual", "baseline"], ["baseline", "future"]]}
    (tmp_path / "config/projects/demo.yaml").write_text(yaml.safe_dump(settings))
    ages = [label for _, _, label in load_method()["age_groups"]["IHME"]]
    pd.DataFrame({
        "geoid": "06075", "geolevl": "county", "age_grp": ages, "sex_grp": "Both",
        "race_grp": "Total", "otcm_nm": "All-cause mortality", "year": 2019, "source": "IHME",
        "mx": 0.01, "mx_lower": 0.008, "mx_upper": 0.012, "q_flag": 0,
    }).to_csv(tmp_path / "data/processed-rates.csv", index=False)  # fmt: skip
    return tmp_path


def test_project_from_homes_to_comparison(project):
    main(["prep", "demo"])
    prep = next((project / "data/processed/demo").iterdir())
    people = pd.read_parquet(prep / "population.parquet")
    assert people.ind_id.tolist() == [3, 4, 5]
    assert people.geoid.str[:11].tolist() == [
        "06075010200",
        "06075010200",
        "06075010100",
    ]
    assert people.race.tolist() == ["Other", "Asian / Pacific Islander", "Hispanic"]
    assert people.aermod_cell_id.tolist() == [4, 3, 0]
    counts = pd.read_csv(prep / "population_qa.csv").iloc[0]
    assert (counts.n_snapped, counts.n_dropped, counts.n_outside_grid) == (1, 1, 1)

    main(["hia", "demo", "--outcomes", "data/processed-rates.csv", "--n-sim", "20"])
    results = next((project / "results/demo").iterdir())
    totals = pd.read_csv(results / "totals_all.csv").set_index(
        ["comparison", "pollutant"]
    )
    expected = 0.01 * sum(1 - 1.03 ** (-x / 5) for x in (5, 4, 1))
    assert totals.y_central_pt["counterfactual_vs_baseline", "PM25"] == pytest.approx(
        expected
    )
    assert totals.y_central_pt["baseline_vs_future", "PM25"] < 0

    main(["compare", str(results), str(results), "--output", "comparison"])
    same = pd.read_csv(project / "comparison/totals_compare.csv")
    assert len(same) == 6 and same["diff"].eq(0).all() and same.ui_overlap.all()
    assert not pd.read_csv(project / "comparison/geo_compare.csv").flagged.any()


def test_scenario_on_another_grid_is_rejected(project):
    folder = project / "data/raw/exposure_data/demo"
    path = folder / "future/Passenger_concentrations.parquet"
    pd.read_parquet(path).iloc[1:].to_parquet(path)
    with pytest.raises(ValueError, match="different grid"):
        prepare(folder, POPULATION, project / "prep")


def test_app_scales():
    paint, legend = color_scale([-4, 0, 4, None], "diverging")
    assert paint == ["#08306b", "#ffffff", "#67000d", GRAY]
    assert legend[2] == ("0", "#ffffff")
    ages = ["85 plus", "5 to 14", "<1 year", "1 to 4"]
    assert sorted(ages, key=age_limits) == ["<1 year", "1 to 4", "5 to 14", "85 plus"]
