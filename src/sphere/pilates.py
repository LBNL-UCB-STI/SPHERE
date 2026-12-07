"""Run SPHERE on the people and concentrations from one PILATES/IMPACTS run."""

from __future__ import annotations

import hashlib
import logging
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
import yaml

from sphere import hia
from sphere.geography import bay_area_tracts

logger = logging.getLogger(__name__)

SOURCE = "AllTraffic"
REQUIRED_INPUTS = ("concentrations", "population", "urbansim_h5", "baseline_outcomes")
SETTINGS = {
    "region",
    "year",
    "run_name",
    "inputs",
    "output_dir",
    "analysis_geo",
    "n_sim",
    "seed",
}


def derive_settings(bridge: dict) -> dict:
    """Build SPHERE settings from the bridge file that PILATES writes."""
    run, sphere = bridge["run"], bridge["sphere"]
    return check_settings(
        {
            "region": run["region"],
            "year": run["start_year"],
            "run_name": run["output_run_name"],
            "analysis_geo": "tract",
            "n_sim": 1000,
            "seed": 2024,
            **sphere,
        }
    )


def check_settings(settings: dict) -> dict:
    if set(settings) != SETTINGS:
        raise ValueError(
            f"SPHERE settings: missing {sorted(SETTINGS - set(settings))}, "
            f"unknown {sorted(set(settings) - SETTINGS)}"
        )
    if settings["region"] != "sfbay":
        raise ValueError("SPHERE baseline rates cover the San Francisco Bay Area only")
    if settings["analysis_geo"] not in hia.ANALYSIS_GEOS:
        raise ValueError(f"analysis_geo must be one of {hia.ANALYSIS_GEOS}")
    if settings["n_sim"] < 1:
        raise ValueError("n_sim must be at least 1")
    inputs = settings["inputs"]
    missing = [name for name in REQUIRED_INPUTS if not inputs.get(name)]
    unknown = set(inputs) - {*REQUIRED_INPUTS, "reference_concentrations"}
    if missing or unknown:
        raise ValueError(f"SPHERE inputs: missing {missing}, unknown {sorted(unknown)}")
    return settings


def load_people(
    population: Path, urbansim_h5: Path, year: int
) -> tuple[pd.DataFrame, dict]:
    """IMPACTS residents with the 2010 census block of their UrbanSim household."""
    people = pd.read_parquet(
        population,
        columns=["person_id", "household_id", "age", "sex", "aermod_cell_id"],
    )
    if people.person_id.duplicated().any():
        raise ValueError("IMPACTS population has duplicate person_id values")
    with pd.HDFStore(urbansim_h5, mode="r") as store:
        households = store[f"/{year}/households"]
    if "household_id" in households:
        households = households.set_index("household_id")
    if not households.index.is_unique:
        raise ValueError("UrbanSim households have duplicate household_id values")
    block = people.household_id.map(households.block_id)
    if block.isna().any():
        raise ValueError(f"{block.isna().sum():,} people have no UrbanSim census block")
    geoid = block.astype("category")
    labels = geoid.cat.categories.astype(str).str.zfill(15)
    if not labels.str.fullmatch(r"\d{15}").all():
        raise ValueError("UrbanSim block_id values are not 15-digit census blocks")
    people["geoid"] = geoid.cat.rename_categories(labels).astype(str)
    tracts = people.geoid.str[:11]
    in_area = people.geoid.str[:5].isin(hia.load_method()["counties"])
    unknown = in_area & ~tracts.isin(bay_area_tracts().index)
    if unknown.any():
        raise ValueError(
            f"{unknown.sum():,} people live in blocks that are not in the 2010 census, "
            f"such as {people.geoid[unknown].iloc[0]}"
        )
    people["sex_grp"] = people.sex.map({1: "Male", 2: "Female"})
    people["race_grp"] = "Total"

    in_grid = people.aermod_cell_id.notna()
    kept = people[in_grid & in_area].reset_index(drop=True)
    summary = {
        "people_read": len(people),
        "outside_grid": int((~in_grid).sum()),
        "outside_bay_area": int((in_grid & ~in_area).sum()),
        "older_than_99_excluded": int(kept.age.gt(99).sum()),
        "people_used": int(kept.age.between(0, 99).sum()),
    }
    if not summary["people_used"]:
        raise ValueError(f"No people left to analyze: {summary}")
    return kept, summary


def load_concentrations(path: Path) -> pd.DataFrame:
    columns = {v["column"]: k for k, v in hia.load_method()["pollutants"].items()}
    table = pd.read_parquet(path, columns=["aermod_cell_id", *columns, "geometry"])
    if table.aermod_cell_id.duplicated().any():
        raise ValueError(f"Duplicate aermod_cell_id values in {path}")
    table = table.rename(columns=columns).set_index("aermod_cell_id")
    if not np.isfinite(table[list(columns.values())].to_numpy(float)).all():
        raise ValueError(f"Missing or infinite concentrations in {path}")
    return table


def check_same_grid(
    current: pd.DataFrame, reference: pd.DataFrame, cells: np.ndarray
) -> None:
    """IMPACTS numbers cells in sequence, so different grids can share the same IDs."""
    if not np.isin(cells, reference.index).all():
        raise ValueError("The reference run is missing grid cells where people live")
    bounds = [
        shapely.bounds(shapely.from_wkb(table.geometry.loc[cells].to_numpy()))
        for table in (current, reference)
    ]
    if not np.allclose(*bounds, rtol=0, atol=1):
        raise ValueError(
            "The reference run uses a different grid (same IDs, other locations)"
        )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def run(settings: dict) -> Path:
    check_settings(settings)
    inputs = {name: Path(path) for name, path in settings["inputs"].items() if path}
    for name, path in inputs.items():
        if not path.is_file():
            raise FileNotFoundError(f"SPHERE input {name} not found: {path}")
    outcomes = hia.read_outcomes(inputs["baseline_outcomes"])
    people, summary = load_people(
        inputs["population"], inputs["urbansim_h5"], settings["year"]
    )
    current = load_concentrations(inputs["concentrations"])
    cells = people.aermod_cell_id.unique()
    if not np.isin(cells, current.index).all():
        raise ValueError("People live in grid cells that have no concentration")

    scenarios = {"current": current}
    comparisons = [(hia.COUNTERFACTUAL, "current")]
    if "reference_concentrations" in inputs:
        scenarios["reference"] = load_concentrations(inputs["reference_concentrations"])
        check_same_grid(current, scenarios["reference"], cells)
        comparisons += [(hia.COUNTERFACTUAL, "reference"), ("reference", "current")]
    exposures = {
        (name, SOURCE): table.drop(columns="geometry").loc[people.aermod_cell_id]
        for name, table in scenarios.items()
    }

    output = Path(settings["output_dir"])
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "sphere_manifest.yaml"
    manifest_path.unlink(missing_ok=True)  # written last, so it marks a complete run
    totals = hia.run_comparisons(
        people, exposures, comparisons, outcomes, output,
        **{key: settings[key] for key in ("analysis_geo", "n_sim", "seed")},
    )  # fmt: skip
    try:
        package_version = version("sphere-hia")
    except PackageNotFoundError:
        package_version = "unknown"
    expected = [r["run_id"] for r in hia.load_method()["runs"]]
    manifest = {
        "model": "sphere",
        "version": package_version,
        "method": "egemmell/SPHERE_R@4739de4",
        "settings": settings,
        "input_sha256": {name: _sha256(path) for name, path in inputs.items()},
        "population": {
            **summary,
            "weights": "none, each simulated person counts as one",
        },
        "comparisons": [f"{reference}_vs_{test}" for reference, test in comparisons],
        "outcome_runs": sorted(totals.run_id.unique().tolist()),
        "outcome_runs_without_results": sorted(set(expected) - set(totals.run_id)),
        "max_pct_people_without_rate": float(totals.pct_pop_excluded.max()),
        "totals": "totals_all.csv",
    }
    manifest_path.write_text(
        yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8"
    )
    logger.info("SPHERE complete: %s", manifest_path)
    return manifest_path
