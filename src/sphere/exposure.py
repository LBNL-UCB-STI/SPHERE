"""Join IMPACTS concentration grids to the homes of the simulated population.

Ported from scripts/03_exposure/prepare_exposure_population.R. PILATES runs don't
need this step, because IMPACTS already assigns people to grid cells.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapely

from sphere.geography import BOUNDARIES, read_boundaries
from sphere.hia import load_method
from sphere.rates import AIAN, ASIAN

logger = logging.getLogger(__name__)

POPULATION = Path(
    "data/raw/simulated_population/"
    "sfbay-tr_capacity_1_5-20230608_activitysim_data_persons.csv"
)  # fmt: skip
SUFFIX = "_concentrations.parquet"
GRID_CRS = 26910  # IMPACTS grid, UTM 10N
HOME_CRS = 4269  # home_x and home_y, NAD83
SNAP_METERS = 500  # homes outside every land block move to the nearest one within this
RACES = {
    1: "White", 2: "Black", 3: AIAN, 4: AIAN, 5: AIAN, 6: ASIAN, 7: ASIAN, 8: "Other", 9: "Other",
}  # fmt: skip


def find_concentrations(folder: Path, grid_scenario: str) -> pd.DataFrame:
    """One row per <scenario>/**/<source>_concentrations.parquet, in a fixed order."""
    paths = sorted(Path(folder).glob(f"*/**/*{SUFFIX}"))
    table = pd.DataFrame({
        "scenario": [p.relative_to(folder).parts[0] for p in paths],
        "source": [p.name.removesuffix(SUFFIX) for p in paths],
        "path": paths,
    })  # fmt: skip
    table = table[~table.scenario.str.contains(r"^[._]|^archive$")]
    if grid_scenario not in set(table.scenario):
        raise ValueError(
            f"No concentration files for scenario {grid_scenario!r} in {folder}"
        )
    names = pd.concat([table.scenario, table.source])
    if not names.str.fullmatch(r"[A-Za-z0-9_-]+").all():
        raise ValueError(
            "Scenario and source names may only use letters, digits, _ and -"
        )
    if pd.concat([table.scenario, table.source.str.lower()], axis=1).duplicated().any():
        raise ValueError("A scenario has the same source twice")
    needed = {
        "aermod_cell_id",
        *(p["column"] for p in load_method()["pollutants"].values()),
    }
    for row in table.itertuples():
        missing = needed - set(pq.read_schema(row.path).names)
        if missing:
            raise ValueError(f"{row.path} is missing columns {sorted(missing)}")
    table["n_cells"] = [pq.read_metadata(path).num_rows for path in table.path]
    table["has_geometry"] = [
        "geometry" in pq.read_schema(path).names for path in table.path
    ]
    return table.sort_values(["scenario", "source"], ignore_index=True)


def _first_match(points: np.ndarray, polygons: np.ndarray) -> np.ndarray:
    """Index of the first polygon touching each point, or -1."""
    point, polygon = shapely.STRtree(polygons).query(points, predicate="intersects")
    match = np.full(len(points), len(polygons))
    np.minimum.at(match, point, polygon)
    return np.where(match == len(polygons), -1, match)


def locate_people(population: Path, grid: pd.DataFrame, boundaries: Path = BOUNDARIES):
    """Give each person a 2010 census block and a grid cell. Returns people and counts."""
    import geopandas as gpd

    columns = [
        "person_id",
        "household_id",
        "age",
        "sex",
        "hispanic",
        "race_id",
        "home_x",
        "home_y",
    ]
    people = pd.read_csv(population, usecols=columns)
    if people.person_id.duplicated().any():
        raise ValueError("The population file has duplicate person_id values")
    blocks = read_boundaries("block", boundaries)
    blocks = blocks[~blocks.water_only.astype(bool)].to_crs(GRID_CRS)
    shapes = blocks.geometry.to_numpy()
    homes = gpd.points_from_xy(people.home_x, people.home_y, crs=HOME_CRS).to_crs(
        GRID_CRS
    )
    homes = np.asarray(homes)

    block = _first_match(homes, shapes)
    outside = np.flatnonzero(block < 0)
    near, found = shapely.STRtree(shapes).query_nearest(
        homes[outside], max_distance=SNAP_METERS, all_matches=False
    )
    block[outside[near]] = found
    cell = _first_match(homes, np.asarray(shapely.from_wkb(grid.geometry)))
    located = pd.DataFrame({
        "ind_id": people.person_id, "hsld_id": people.household_id,
        "geoid": blocks.GEOID.to_numpy()[block], "age": people.age,
        "sex": people.sex.map({1: "Male", 2: "Female"}),
        "race": people.race_id.map(RACES).mask(people.hispanic.eq(1), "Hispanic"),
        "aermod_cell_id": grid.aermod_cell_id.to_numpy()[cell],
    })  # fmt: skip
    kept = located[(block >= 0) & (cell >= 0)].sort_values("ind_id", ignore_index=True)
    counts = {
        "prep_geo": "block",
        "tiger_year": 2019,
        "n_pop": len(people),
        "n_snapped": len(near),
        "n_dropped": int((block < 0).sum()),
        "n_outside_grid": int(((block >= 0) & (cell < 0)).sum()),
        "n_race_na": int(located.race.isna().sum()),
        "n_sex_bad": int(located.sex.isna().sum()),
        "n_final": len(kept),
    }
    return kept, counts


def prepare(
    folder: Path,
    population: Path,
    output: Path,
    *,
    grid_scenario: str = "baseline",
    boundaries: Path = BOUNDARIES,
) -> None:
    """Write population.parquet, one exposure file per scenario and source, and a manifest."""
    inventory = find_concentrations(folder, grid_scenario)
    grids = inventory[inventory.scenario.eq(grid_scenario) & inventory.has_geometry]
    if grids.empty:
        raise ValueError(f"No file in {grid_scenario!r} has a geometry column")
    grid_path = grids.path[grids.n_cells.idxmax()]
    grid = pd.read_parquet(grid_path, columns=["aermod_cell_id", "geometry"])
    if grid.aermod_cell_id.duplicated().any():
        raise ValueError(f"Duplicate aermod_cell_id values in {grid_path}")
    people, counts = locate_people(population, grid, boundaries)
    if people.empty:
        raise ValueError(f"Nobody lives inside the grid: {counts}")
    logger.info("People: %s", counts)

    pollutants = {v["column"]: k for k, v in load_method()["pollutants"].items()}
    manifest = []
    output.mkdir(parents=True)
    people.to_parquet(output / "population.parquet", index=False)
    pd.DataFrame([counts]).to_csv(output / "population_qa.csv", index=False)
    for row in inventory.itertuples():
        table = pd.read_parquet(row.path, columns=["aermod_cell_id", *pollutants])
        table = table.rename(columns=pollutants).set_index("aermod_cell_id")
        if (
            not table.index.is_unique
            or not people.aermod_cell_id.isin(table.index).all()
        ):
            raise ValueError(
                f"{row.path} uses a different grid (duplicate or missing cells)"
            )
        values = table.loc[people.aermod_cell_id].reset_index(drop=True)
        file = f"exposure/{row.scenario}/{row.source}.parquet"
        (output / file).parent.mkdir(parents=True, exist_ok=True)
        pd.concat([people[["geoid", "ind_id"]], values], axis=1).to_parquet(
            output / file, index=False
        )
        manifest.append({
            "scenario": row.scenario, "source": row.source, "file": file,
            "input_path": str(row.path), "n_cells_input": row.n_cells, "n_persons": len(people),
            "n_missing": int(values.isna().any(axis=1).sum()),
            **{f"{p}_{name}": value for p in values for name, value in (
                ("mean", values[p].mean()), ("max", values[p].max()),
                ("n_neg", int(values[p].lt(0).sum())))},
        })  # fmt: skip
    manifest = pd.DataFrame(manifest)
    manifest.to_csv(output / "manifest.csv", index=False)
    if manifest.n_cells_input.nunique() > 1:
        logger.warning(
            "Input files have different numbers of grid cells, see manifest.csv"
        )
    if manifest.n_missing.any():
        logger.warning("Some people have missing concentrations, see manifest.csv")
    means = manifest.filter(like="_mean").columns
    same = manifest.groupby("scenario")[["source", *means]].apply(
        lambda t: t.to_csv(index=False)
    )
    if same.duplicated().any():
        logger.warning(
            "Identical scenarios: %s", list(same.index[same.duplicated(keep=False)])
        )
    logger.info("Wrote %s", output)
