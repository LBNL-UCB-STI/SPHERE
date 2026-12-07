"""Run SPHERE on a prep folder written by SPHERE_R's prepare_exposure_population.R."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from sphere import hia


def load_prep(prep: Path, sources: list[str] | None = None):
    people = pd.read_parquet(
        prep / "population.parquet", columns=["ind_id", "geoid", "age", "sex", "race"]
    ).rename(columns={"sex": "sex_grp", "race": "race_grp"})
    people["geoid"] = people.geoid.astype(str)
    if people.ind_id.duplicated().any() or people.geoid.str.len().ne(15).any():
        raise ValueError("The prep folder needs unique people located in census blocks")
    manifest = pd.read_csv(
        prep / "manifest.csv", dtype={"scenario": str, "source": str}
    )
    unknown = set(sources or []) - set(manifest.source)
    if unknown:
        raise ValueError(f"Sources not in the prep folder: {sorted(unknown)}")
    exposures = {}
    for row in manifest.itertuples():
        if sources and row.source not in sources:
            continue
        table = pd.read_parquet(prep / row.file)
        if not table.ind_id.equals(people.ind_id):
            raise ValueError(f"People in {row.file} do not match population.parquet")
        exposures[row.scenario, row.source] = table[
            list(hia.load_method()["pollutants"])
        ]
    return people, exposures
