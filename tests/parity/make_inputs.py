"""Write made-up people, concentrations and health rates for the R comparison."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from sphere.hia import load_method

root = Path(sys.argv[1])
rng = np.random.default_rng(7)
method = load_method()
pollutants = list(method["pollutants"])
tracts = [
    f"{c}{t:06d}" for c in ("06001", "06075", "06041") for t in (400100, 400200, 400300)
]
blocks = [f"{t}{b}" for t in tracts for b in ("1000", "1001", "2000")]

n = 1500
people = pd.DataFrame({
    "ind_id": np.arange(1, n + 1), "hsld_id": np.arange(1, n + 1) // 3,
    "geoid": rng.choice(blocks, n), "age": rng.integers(0, 103, n),
    "sex": rng.choice(["Male", "Female"], n),
    "race": rng.choice(["Hispanic", "White", "Black", "Asian / Pacific Islander", "Other"], n),
    "aermod_cell_id": rng.integers(0, 60, n),
})  # fmt: skip
prep = root / "data/processed/parity/prep_20260101_000000"
rows = []
for scenario, scale in (("baseline", 1.0), ("future", 0.7)):
    (prep / "exposure" / scenario).mkdir(parents=True, exist_ok=True)
    cells = rng.gamma(2, 1, (60, 3)) * [0.8, 4, 0.2] * scale
    table = people[["geoid", "ind_id"]].copy()
    table[pollutants] = cells[people.aermod_cell_id]
    file = f"exposure/{scenario}/Passenger.parquet"
    table.to_parquet(prep / file, index=False)
    rows.append({"scenario": scenario, "source": "Passenger", "file": file})
people.to_parquet(prep / "population.parquet", index=False)
pd.DataFrame(rows).to_csv(prep / "manifest.csv", index=False)
pd.DataFrame([{"prep_geo": "block"}]).to_csv(prep / "population_qa.csv", index=False)

areas = {"tract": tracts[:-1], "county": ["06001", "06075", "06041"], "state": ["06"]}
done, rates = set(), []
for run in method["runs"]:
    for geoid in areas[run["geolevl"]]:
        for _, _, age in method["age_groups"][run["ages"]]:
            for sex in ("Both", "Male", "Female"):
                for race in ("Total", "Hispanic", "White", "Black"):
                    key = (geoid, run["outcome"], run["source"], age, sex, race)
                    if key in done:
                        continue
                    done.add(key)
                    mx = float(rng.uniform(0.001, 0.05))
                    flag = int(rng.choice([0, 1, 2])) if len(run["q_flags"]) > 1 else 0
                    if flag == 1:
                        mx = 0.02  # copies of one imputed rate share a draw
                    rates.append({
                        "geoid": geoid, "geolevl": run["geolevl"], "lctn_nm": geoid,
                        "age_grp": age, "sex_grp": sex, "race_grp": race,
                        "otcm_nm": run["outcome"], "year": "2019", "source": run["source"],
                        "mx_name": "made up", "mx": mx, "mx_lower": mx * 0.8,
                        "mx_upper": mx * 1.3, "q_flag": flag,
                    })  # fmt: skip
rates = pd.DataFrame(rates)
rates.loc[rates.index % 29 == 0, ["mx_lower", "mx_upper"]] = np.nan  # no interval
rates.loc[rates.index % 97 == 0, "mx"] = 0.0
rates.to_csv(
    root / "data/processed/all_baseline_outcomes.csv", index=False, na_rep="NA"
)
