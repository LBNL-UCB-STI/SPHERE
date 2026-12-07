"""Write made-up raw health files in the layouts of the real sources."""

import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from sphere.geography import bay_area_tracts, county_centroids
from sphere.hia import load_method

ORIGINS = ["Hispanic or Latino", "Not Hispanic or Latino", "Not Stated"]
RACES = ["American Indian or Alaska Native", "Asian or Pacific Islander",
         "Black or African American", "White"]  # fmt: skip
WONDER_AGES = ["< 1 year", "1-4 years", "5-14 years", "15-24 years", "25-34 years", "35-44 years",
               "45-54 years", "55-64 years", "65-74 years", "75-84 years", "85+ years",
               "Not Stated"]  # fmt: skip


def wonder(rng, level, name):
    columns = {"Ten-Year Age Groups": WONDER_AGES}
    if "sex" in name:
        columns["Sex"] = ["Female", "Male"]
    if name == "age_sex_race_hisp":
        columns["Sex"] = ["Female", "Male", "Both"]
    if "race" in name:
        columns["Race"] = RACES
    if "hisp" in name or name == "age_sex_race":
        columns["Hispanic Origin"] = ORIGINS
    areas = (
        county_centroids()[["geoid", "name"]].to_numpy()
        if level == "county"
        else [("06", "")]
    )
    rows = []
    for (geoid, county), *cell in product(areas, *columns.values()):
        row = dict(zip(columns, cell, strict=True))
        rank = WONDER_AGES.index(row["Ten-Year Age Groups"])
        population = int(rng.integers(50, 90_000)) * (40 if level == "state" else 1)
        deaths = int(rng.poisson(population * 2e-6 * 2.4**rank))
        if row.get("Race") == RACES[0] and rank < 2:
            population, deaths = 0, 5  # no usable denominator
        if row.get("Race") == RACES[1] and rank == 2:
            deaths = 4  # suppressed in every county: falls back to the state
        if row.get("Race") == RACES[1] and rank == 2 and level == "state":
            deaths = 30 if row.get("Sex") == "Female" else 3
        unstated = row.get("Hispanic Origin") == "Not Stated"
        rows.append({
            "Notes": "", f"{level.title()}": f"{county} County, CA" if county else "California",
            f"{level.title()} Code": geoid.lstrip("0") if rank % 2 else geoid, **row,
            "Deaths": "Suppressed" if 0 < deaths < 10 else deaths,
            "Population": "Not Applicable" if unstated or rank == 11 else population,
        })  # fmt: skip
    total = {**rows[0], "Notes": "Total", "Deaths": 99999}
    return pd.DataFrame([*rows, total, {"Notes": "Dataset: made up"}])


def ihme(rng, sexes, races, *, state):
    ages = [label for _, _, label in load_method()["age_groups"]["IHME"]] + ["All Ages"]
    rows = []
    table = county_centroids()
    areas = [(g.lstrip("0"), f"{n} County (California)") for g, n in
             table[["geoid", "name"]].to_numpy()]  # fmt: skip
    if state:
        areas += [("6", "California"), ("1001", "Autauga County (Alabama)")]
    for (fips, name), sex, race, age in product(areas, sexes, races, ages):
        mx = rng.uniform(0, 0.05)
        missing = race == "AIAN" and fips == "6041"
        rows.append({
            "fips": fips, "location_name": name, "age_name": age, "sex_name": sex,
            "race_name": race, "cause_name": "x", "year": 2019, "metric_name": "Rate",
            **({} if missing else {"val": mx, "lower": mx * 0.8, "upper": mx * 1.2}),
        })  # fmt: skip
    return pd.DataFrame(rows)


def main(root: Path) -> None:
    rng = np.random.default_rng(11)
    raw = root / "data/raw/baseline_health_outcomes"
    raw.mkdir(parents=True, exist_ok=True)
    (root / "data/raw/population_data").mkdir(parents=True, exist_ok=True)

    def save(table, name):
        table.to_csv(raw / name, index=False)

    for level, names in (
        (
            "state",
            [
                "age",
                "age_sex",
                "age_hisp",
                "age_sex_hisp",
                "age_race_hisp",
                "age_sex_race",
            ],
        ),
        ("county", ["age", "age_sex", "age_hisp", "age_sex_hisp", "age_sex_race_hisp"]),
    ):
        for name in names:
            save(wonder(rng, level, name), f"ihd_mortality_{level}_2019_CDC_{name}.csv")

    races = ["Total", "Latino", "White", "Black", "AIAN"]
    save(ihme(rng, ["Both"], [*races, "API"], state=False),
         "IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV")  # fmt: skip
    for sex in ("Both", "Female", "Male"):
        save(ihme(rng, [sex], [*races, "Asian"], state=True),
             "IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_"
             f"{sex.upper()}_Y2025M06D15.csv")  # fmt: skip

    tracts = [*bay_area_tracts().index[::40], "06087100100"]
    save(pd.DataFrame([
        {"Row": t[:5].lstrip("0"), "Column": t[5:].lstrip("0"), "Start Age": a, "End Age": b,
         "Value": rng.uniform(0, 0.1)}
        for t in tracts for a, b, _ in load_method()["age_groups"]["USALEEP"]
    ]), "BenMAP_Ready_USALEEP_AllCauseRates_2020.csv")  # fmt: skip

    ages = ["<1 year", "12-23 months", "2-4 years"]
    ages += [f"{a}-{a + 4} years" for a in range(5, 95, 5)] + ["95+ years", "All ages"]
    save(pd.DataFrame([
        {"Measure": measure, "Metric": "Rate", "age": age, "sex": sex, "year": 2019,
         "value": f"{value:,.2f}", "lower": f"{value * 0.7:,.2f}", "upper": f"{value * 1.4:,.2f}"}
        for measure, sex, age in product(["Incidence", "Deaths"], ["Both", "Males", "Female"], ages)
        for value in [rng.uniform(100, 7000)]
    ]), "IHME_GBD_2019_asthma.csv")  # fmt: skip

    bay = county_centroids().set_index("geoid").name[load_method()["counties"]]
    save(pd.DataFrame([
        {"County": county, "Sex": sex, "Race": race, "Setting": setting, "Number of Cases":
         "<11" if count < 11 else f"{count:,}"}
        for county, sex, race, setting in product(
            bay, ["Male", "Female", "Unknown"],
            ["White", "Black", "Asian/Pacific Islander", "Hispanic", "Other"], ["ED", "PDD"])
        for count in [int(rng.choice([3, 12, 15, 400, 2500]))]
    ]), "ALRI_2019_CS3044.csv")  # fmt: skip
    with (
        root / "data/raw/population_data/ca.1990_2024.singleages.through89.90plus.txt"
    ).open("w") as stream:
        for year, county, race, origin, sex, age in product(
            ("2018", "2019"), [*bay.index, "06087"], "1234", "01", "12", range(0, 25, 3)
        ):
            if (county, race) == ("06055", "2"):
                continue  # no denominator
            stream.write(f"{year}CA{county}99{race}{origin}{sex}{age:02d}"
                         f"{rng.integers(5, 9000):08d}\n")  # fmt: skip

    rows = []
    for county, age in product(
        [*county_centroids().name, "California", "Del Norte, Siskiyou"],
        [
            "0–4 years",
            "5-17 years",
            "0-17 years",
            "18+ years",
            "18-64 years",
            "65+ years",
        ],
    ):
        mx = round(rng.uniform(4, 20), 1)
        comment = rng.choice(
            ["", "", "This estimate is statistically unstable.", "hidden"]
        )
        if county == "California":
            comment = ""
        if age == "65+ years" and county != "California":
            comment = "hidden"  # no county donor: falls back to the state
        if (county, age) == ("Napa", "0-17 years"):
            continue  # not published
        row = {"COUNTY": county, "YEARS": "2021–2022", "AGE GROUP": age}
        if comment == "hidden":
            comment = "Prevalence not available due to unreliable estimate"
        else:
            row |= {"CURRENT PREVALENCE": mx,
                    "95% CONFIDENCE INTERVAL": f"({mx * 0.7:.1f}–{mx * 1.3:.1f})"}  # fmt: skip
        rows += [
            {**row, "COMMENT": comment},
            {**row, "YEARS": "2019-2020", "COMMENT": comment},
        ]
    save(pd.DataFrame(rows), "current-asthma-prevalence-by-county-2015-2022_CHIS.csv")

    save(pd.DataFrame([
        {"StateAbbr": "CA", "TractFIPS": t.lstrip("0"), "CASTHMA_CrudePrev": 9 + i / 10,
         "CASTHMA_Crude95CI": f"({8 + i / 10:.1f}, {10 + i / 10:.1f})"}
        for i, t in enumerate(tracts)
    ]), "PLACES__Census_Tract_Data_(GIS_Friendly_Format),_2021_release_20260402.csv")  # fmt: skip
    save(pd.DataFrame([
        {"StateAbbr": "CA", "LocationName": name, "LocationID": geoid, "MeasureId": measure,
         "Data_Value_Type": kind, "Data_Value": round(rng.uniform(7, 12), 1),
         "Low_Confidence_Limit": 6.5, "High_Confidence_Limit": 12.5}
        for geoid, name in bay.items() for measure in ("CASTHMA", "OBESITY")
        for kind in ("Crude prevalence", "Age-adjusted prevalence")
    ]), "PLACES__Local_Data_for_Better_Health,_County_Data_2021_release_20260402.csv")  # fmt: skip


if __name__ == "__main__":
    main(Path(sys.argv[1]))
