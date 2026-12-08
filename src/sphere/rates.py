"""Prepare the baseline health rates from the raw source files.

Ported from scripts/01_population and scripts/02_baseline_outcomes. All sources go
into one file, all_baseline_outcomes.csv. Rates are per person (or person-year).

q_flag: 0 reliable, 1 suppressed and imputed, 2 unstable, 3 no estimate.
"""

from __future__ import annotations

import json
import logging
import math
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

from sphere.geography import bay_area_tracts, county_centroids, county_neighbors
from sphere.hia import GEOID_LENGTH, load_method

logger = logging.getLogger(__name__)

RAW = Path("data/raw/baseline_health_outcomes")
SEER = Path("data/raw/population_data/ca.1990_2024.singleages.through89.90plus.txt")
OUTPUT = Path("data/processed/all_baseline_outcomes.csv")

AIAN, ASIAN = "American Indian / Alaskan Native", "Asian / Pacific Islander"
RACES = ["Total", "Hispanic", "White", "Black", AIAN, ASIAN]
SEXES = ["Both", "Male", "Female"]
UNITS = ["deaths per person-year", "cases per person-year", "prevalence"]
COLUMNS = [
    "geoid", "geolevl", "lctn_nm", "age_grp", "sex_grp", "race_grp", "otcm_nm", "year",
    "source", "mx_name", "mx", "mx_lower", "mx_upper", "q_flag",
]  # fmt: skip
KEY = ["geoid", "age_grp", "sex_grp", "race_grp", "otcm_nm", "source", "year"]
IHME_RACES = {
    "Total": "Total", "Latino": "Hispanic", "White": "White", "Black": "Black",
    "AIAN": AIAN, "API": ASIAN, "Asian": ASIAN,
}  # fmt: skip
NEIGHBORS = 3  # counties used to impute a suppressed rate
UNRELIABLE_BELOW = 20  # deaths or visits


def counties() -> dict[str, str]:
    """Bay Area county names by geoid."""
    names = county_centroids().set_index("geoid").name
    return names[load_method()["counties"]].to_dict()


def read_text(path: Path) -> pd.DataFrame:
    """Read a CSV as text, with blank and NA cells missing, as readr does."""
    table = pd.read_csv(
        path,
        dtype=str,
        keep_default_na=False,
        na_values=["", "NA"],
        encoding="utf-8-sig",
    )
    return table.apply(lambda column: column.str.strip())


def number(values: pd.Series) -> pd.Series:
    """First number in each text, allowing thousands separators."""
    found = values.str.replace(",", "").str.extract(r"(-?\d*\.?\d+(?:[eE][-+]?\d+)?)")[
        0
    ]
    return found.astype(float)


def mapped(values: pd.Series, mapping: dict, name: str) -> pd.Series:
    unknown = set(values.dropna()) - set(mapping)
    if unknown or values.isna().any():
        raise ValueError(f"{name} values with no mapping: {sorted(unknown) or 'blank'}")
    return values.map(mapping)


def check(table: pd.DataFrame, name: str) -> pd.DataFrame:
    """Stop on anything the health calculation can't use."""

    def require(ok, message):
        if not ok:
            raise ValueError(f"{name}: {message}")

    require(
        set(COLUMNS) <= set(table),
        f"missing columns {sorted(set(COLUMNS) - set(table))}",
    )
    for column, allowed in (
        ("race_grp", RACES),
        ("sex_grp", SEXES),
        ("mx_name", UNITS),
    ):
        require(table[column].isin(allowed).all(), f"unknown {column}")
    aggregate = table.age_grp.str.lower().isin(["all ages", "age-standardized"])
    require(
        table.age_grp.notna().all() and not aggregate.any(),
        "missing or all-ages age_grp",
    )
    areas = {
        "tract": set(bay_area_tracts().index),
        "county": set(counties()),
        "state": {"06"},
    }
    require(table.geolevl.isin(areas).all(), "unknown geolevl")
    for level, rows in table.groupby("geolevl"):
        unknown = sorted(set(rows.geoid) - areas[level])
        require(
            not unknown, f"not a 2010 Bay Area {level} or California: {unknown[:5]}"
        )
    require(not table.duplicated(KEY).any(), "duplicate strata")
    require(
        (table.mx.notna() | table.q_flag.eq(3)).all(), "missing rates without q_flag 3"
    )
    require(not table.mx.lt(0).any(), "negative rates")
    if table.mx.gt(1).any():
        logger.warning("%s: rates above 1 suggest per 1,000 or per 100,000 units", name)
    if "tract" in set(table.geolevl):
        land = bay_area_tracts()
        missing = set(land.index[land]) - set(table.geoid)
        if missing:
            logger.info("%s: %d land tracts have no rate", name, len(missing))
    logger.info("%s: %s rows", name, f"{len(table):,}")
    return table


def require_counties(table: pd.DataFrame, name: str) -> None:
    missing = set(counties()) - set(table.geoid)
    if missing:
        raise ValueError(f"{name}: no rows for counties {sorted(missing)}")


def impute_nearest(
    need: pd.DataFrame, donors: pd.DataFrame, by: list[str]
) -> pd.DataFrame:
    """Combine the nearest counties that have a value in the same stratum.

    Donors with ``count`` and ``pop`` are pooled into one area. Donors with ``mx`` are
    averaged. Returns mx_imp, se_imp and impute_src, indexed like ``need``.
    """
    pooled = "count" in donors
    values = ["count", "pop"] if pooled else ["mx"]
    candidates = (
        need[["geoid", *by]]
        .rename_axis("row")
        .reset_index()
        .merge(county_neighbors(), on="geoid")
        .merge(donors[["geoid", *by, *values]].rename(columns={"geoid": "nb_geoid"}),
               on=["nb_geoid", *by])
        .sort_values(["row", "dist_km"])
    )  # fmt: skip
    nearest = candidates[candidates.groupby("row").cumcount() < NEIGHBORS]
    names = county_centroids().set_index("geoid").name
    groups = nearest.assign(name=nearest.nb_geoid.map(names)).groupby("row")
    result = groups.agg(n=("name", "size"), names=("name", ", ".join))
    if pooled:
        total = groups[values].sum()
        result["mx_imp"] = total["count"] / total["pop"]
        result["se_imp"] = np.sqrt(total["count"]) / total["pop"]
    else:
        result["mx_imp"] = groups.mx.mean()
    label = "pooled rate" if pooled else "mean"
    result["impute_src"] = (
        f"{label} of "
        + result.n.astype(str)
        + " nearest counties ("
        + result.names
        + ")"
    )
    return result.drop(columns=["n", "names"])


def add_count_rates(table: pd.DataFrame, population: str) -> pd.DataFrame:
    """Rates and 95% intervals from counts: exact Poisson, or log-scale if imputed."""
    from scipy.stats import chi2

    count, people = table.n_pt, table[population]
    table["mx"] = (count / people).where(table.q_flag.ne(3))
    spread = np.exp(1.96 * np.sqrt(table.n_var) / count.where(count > 0))
    exact_low = np.where(count > 0, chi2.ppf(0.025, 2 * count.where(count > 0)) / 2, 0)
    exact_high = chi2.ppf(0.975, 2 * (count + 1)) / 2
    exact = table.n_imputed.eq(0)
    table["mx_lower"] = (table.mx / spread).mask(exact, exact_low / people)
    table["mx_upper"] = (table.mx * spread).mask(exact, exact_high / people)
    table.loc[table.q_flag.eq(3), ["mx_lower", "mx_upper"]] = np.nan
    return table


# --- All-cause and lung cancer mortality -------------------------------------


def usaleep(raw: Path) -> pd.DataFrame:
    """All-cause mortality by tract. 2010-2015 life tables, already annual rates."""
    table = read_text(raw / "BenMAP_Ready_USALEEP_AllCauseRates_2020.csv")
    ages = {(a, b): label for a, b, label in load_method()["age_groups"]["USALEEP"]}
    bands = pd.Series(
        list(zip(number(table["Start Age"]), number(table["End Age"]), strict=True)),
        table.index,
    )
    county, tract = table.Row.str.zfill(5), table.Column.str.zfill(6)
    return pd.DataFrame({
        "geoid": county + tract, "geolevl": "tract",
        "lctn_nm": county.map(counties()) + " tract " + tract,
        "age_grp": mapped(bands, ages, "USALEEP age"), "sex_grp": "Both", "race_grp": "Total",
        "otcm_nm": "All-cause mortality", "year": "2020", "source": "USALEEP",
        "mx_name": UNITS[0], "mx": table.Value.astype(float), "mx_lower": np.nan,
        "mx_upper": np.nan, "q_flag": 0,
    })[county.isin(counties())]  # fmt: skip


def _ihme(paths: list[Path], outcome: str, *, state: bool) -> pd.DataFrame:
    table = pd.concat([read_text(path) for path in paths], ignore_index=True)
    if state:
        table = table[table.location_name.str.contains("California", na=False)]
        if table.metric_name.nunique() != 1:
            raise ValueError(f"{outcome}: expected one metric_name")
    race = mapped(table.race_name, IHME_RACES, "IHME race_name")
    sex = mapped(table.sex_name, dict(zip(SEXES, SEXES, strict=True)), "IHME sex_name")
    is_state = table.fips.str.len().le(2) & state
    geoid = table.fips.str.zfill(5).mask(is_state, table.fips.str.zfill(2))
    result = pd.DataFrame({
        "geoid": geoid, "geolevl": np.where(is_state, "state", "county"),
        "lctn_nm": geoid.map({**counties(), "06": "California"}), "age_grp": table.age_name,
        "sex_grp": sex, "race_grp": race, "otcm_nm": outcome, "year": table.year,
        "source": "IHME", "mx_name": UNITS[0], "mx": table.val.astype(float),
        "mx_lower": table.lower.astype(float), "mx_upper": table.upper.astype(float),
        "q_flag": np.where(table.val.isna(), 3, 0),
    })  # fmt: skip
    areas = {*counties(), *(["06"] if state else [])}
    keep = geoid.isin(areas) & ~table.age_name.isin(["All Ages", "Age-standardized"])
    result = result[keep]
    require_counties(result, f"IHME {outcome}")
    if state and "06" not in set(result.geoid):
        raise ValueError(f"IHME {outcome}: no California rows")
    return result


def ihme_all_cause(raw: Path) -> pd.DataFrame:
    name = "IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV"
    return _ihme([raw / name], "All-cause mortality", state=False)


def ihme_lung_cancer(raw: Path) -> pd.DataFrame:
    name = "IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_{}_Y2025M06D15.csv"
    paths = [raw / name.format(sex) for sex in ("BOTH", "FEMALE", "MALE")]
    return _ihme(paths, "Lung cancer mortality", state=True)


# --- Ischemic heart disease mortality (CDC WONDER) ---------------------------

# Each output group comes from one export, so no death is counted twice. County
# exports must cover all 58 counties, because neighbors are used for imputation.
WONDER_FILES = [
    ("state", "total", ["age", "age_sex"]),
    ("state", "hispanic", ["age_hisp", "age_sex_hisp"]),
    ("state", "non_hispanic", ["age_race_hisp", "age_sex_race"]),
    ("county", "total", ["age", "age_sex"]),
    ("county", "hispanic", ["age_hisp", "age_sex_hisp"]),
    ("county", "non_hispanic", ["age_sex_race_hisp"]),
]
WONDER_COLUMNS = {
    "geoid": ["County Code", "State Code"],
    "age_grp": ["Ten-Year Age Groups"],
    "sex_grp": ["Sex"],
    "race_grp": ["Race", "Single Race 6"],
    "hisp_grp": ["Hispanic Origin"],
}
WONDER_DEFAULTS = {
    "age_grp": "All ages", "sex_grp": "Both", "race_grp": "Total", "hisp_grp": "Total",
}  # fmt: skip
WONDER_RACES = {
    "White": "White",
    "Black or African American": "Black",
    "American Indian or Alaska Native": AIAN,
    "Asian or Pacific Islander": ASIAN,
    "Asian": ASIAN,
    "Native Hawaiian or Other Pacific Islander": ASIAN,
}
HISPANIC, NOT_HISPANIC, NOT_STATED = (
    "Hispanic or Latino",
    "Not Hispanic or Latino",
    "Not Stated",
)
STRATA = list(WONDER_DEFAULTS)
SUPPRESSED = (1, 9)  # WONDER hides counts of 1 to 9


def _read_wonder(path: Path, level: str, role: str) -> pd.DataFrame:
    table = read_text(path)
    if "Notes" in table:
        table = table[table.Notes.ne("Total")]
    result = pd.DataFrame(
        {"file": path.name, "role": role, "geolevl": level}, table.index
    )
    for name, options in WONDER_COLUMNS.items():
        found = next((option for option in options if option in table), None)
        result[name] = table[found] if found else WONDER_DEFAULTS[name]
    result["geoid"] = result.geoid.str.zfill(GEOID_LENGTH[level])
    result["age_grp"] = (
        result.age_grp.replace({"< 1 year": "< 1", "85+ years": "85 plus"})
        .str.removesuffix(" years")
        .str.replace("-", " to ")
    )
    result["population"] = pd.to_numeric(table.Population, errors="coerce")
    result["deaths"] = pd.to_numeric(table.Deaths, errors="coerce")
    result["suppressed"] = table.Deaths.eq("Suppressed")
    return result[result.geoid.notna()]


def _warn_not_stated(cells: pd.DataFrame) -> None:
    """Deaths of unstated Hispanic origin count as non-Hispanic. Warn if there are many."""
    cells = cells[cells.age_grp.ne(NOT_STATED) & cells.hisp_grp.ne("Total")]
    low, high = (
        cells.deaths.fillna(0) + limit * cells.suppressed for limit in SUPPRESSED
    )
    unstated = cells.hisp_grp.eq(NOT_STATED)
    most = high.where(unstated, 0).groupby(cells.file).sum()
    share = most / (most + low.mask(unstated, 0).groupby(cells.file).sum())
    for file, value in share[share > 0.02].items():
        logger.warning(
            "%s: Hispanic origin is unstated for up to %.1f%%", file, 100 * value
        )


def wonder_heart_disease(raw: Path) -> pd.DataFrame:
    """Suppressed county counts are imputed from the nearest counties in the same stratum.

    If no county has a rate, the California rate is used, then the midpoint of 1 to 9.
    """
    cells = pd.concat(
        [
            _read_wonder(
                raw / f"ihd_mortality_{level}_2019_CDC_{name}.csv", level, role
            )
            for level, role, names in WONDER_FILES
            for name in names
        ],
        ignore_index=True,
    )
    _warn_not_stated(cells)
    cells = cells[cells.age_grp.ne(NOT_STATED)]  # no denominator for unknown ages
    key = ["geoid", "geolevl", *STRATA]
    if cells.duplicated(key).any():
        raise ValueError("CDC WONDER: duplicate strata across the input files")
    for (file, role), rows in cells.groupby(["file", "role"]):
        if (
            role != "total"
            and not rows.hisp_grp.isin([HISPANIC, NOT_HISPANIC, NOT_STATED]).any()
        ):
            raise ValueError(f"{file}: export it grouped by Hispanic Origin")
        if role == "non_hispanic" and not rows.race_grp.isin(WONDER_RACES).any():
            raise ValueError(f"{file}: export it grouped by Race")
        if rows.geolevl.iloc[0] == "county" and rows.geoid.nunique() < len(
            county_centroids()
        ):
            raise ValueError(f"{file}: export all 58 California counties")

    # Cells of unstated origin add deaths, not people. Their rate is per
    # non-Hispanic person of the same stratum.
    group = [column for column in key if column != "hisp_grp"]
    origin = cells[cells.hisp_grp.eq(NOT_HISPANIC)].set_index(group).population
    unstated = cells.hisp_grp.eq(NOT_STATED)
    per = origin.reindex(pd.MultiIndex.from_frame(cells[group])).to_numpy()
    cells["pop"] = cells.population.mask(unstated, per)
    cells.loc[unstated, "population"] = 0
    has_pop = cells["pop"].gt(0)

    observed = cells[cells.deaths.notna() & has_pop].rename(columns={"deaths": "count"})
    need = cells[cells.suppressed & has_pop]
    county_need = need[need.geolevl.eq("county")]
    nearest = impute_nearest(
        county_need, observed[observed.geolevl.eq("county")], STRATA
    )
    state = observed[observed.geolevl.eq("state") & observed.geoid.eq("06")].set_index(
        STRATA
    )
    rest = county_need.drop(nearest.index)
    state = state.reindex(pd.MultiIndex.from_frame(rest[STRATA])).set_axis(rest.index)
    fallback = pd.DataFrame({
        "mx_imp": state["count"] / state["pop"],
        "se_imp": np.sqrt(state["count"]) / state["pop"],
        "impute_src": "California rate, same stratum",
    }).dropna()  # fmt: skip
    cells = cells.join(pd.concat([nearest, fallback]))

    low, high = SUPPRESSED
    midpoint = cells.suppressed & has_pop & cells.mx_imp.isna()
    cells["n_pt"] = (
        cells.deaths.fillna((cells.mx_imp * cells["pop"]).clip(low, high))
        .mask(midpoint, (low + high) / 2)
    )  # fmt: skip
    cells["n_var"] = (
        cells.deaths.fillna((cells.se_imp * cells["pop"]) ** 2)
        .mask(midpoint, ((high - low + 1) ** 2 - 1) / 12)
    )  # fmt: skip
    cells["n_min"] = cells.deaths.mask(cells.suppressed, low)
    cells.loc[midpoint, "impute_src"] = "midpoint of 1-9 (no rate in any donor)"
    no_estimate = cells.population.isna() | cells.n_pt.isna()

    non_hispanic = cells.role.eq("non_hispanic") & cells.hisp_grp.isin(
        [NOT_HISPANIC, NOT_STATED]
    )
    total = (
        cells.role.eq("total") & cells.hisp_grp.eq("Total") & cells.race_grp.eq("Total")
    )
    cells["race_grp"] = (
        cells.race_grp.map(WONDER_RACES).where(non_hispanic)
        .mask(cells.role.eq("hispanic") & cells.hisp_grp.eq(HISPANIC), "Hispanic")
        .mask(total, "Total")
    )  # fmt: skip
    cells = cells.assign(no_estimate=no_estimate)[cells.race_grp.notna()]
    groups = cells.groupby(["geoid", "geolevl", "age_grp", "sex_grp", "race_grp"])
    if groups.file.nunique().gt(1).any():
        raise ValueError("CDC WONDER: an output group combines more than one file")
    table = groups.agg(
        population=("population", "sum"), n_pt=("n_pt", "sum"), n_var=("n_var", "sum"),
        n_min=("n_min", "sum"), n_imputed=("suppressed", "sum"),
        no_estimate=("no_estimate", "any"),
        impute_src=("impute_src", lambda s: "; ".join(sorted(s.dropna().unique())) or None),
    ).reset_index()  # fmt: skip
    table["q_flag"] = np.select(
        [
            table.no_estimate | table.population.le(0),
            table.n_imputed.gt(0) & table.n_min.lt(UNRELIABLE_BELOW),
            table.n_pt.lt(UNRELIABLE_BELOW),
        ],
        [3, 1, 2],
        0,
    )
    table = add_count_rates(table, "population")
    table = table[table.geoid.isin([*counties(), "06"]) & table.age_grp.ne("All ages")]
    require_counties(table, "CDC WONDER")
    # WONDER's data use terms don't allow publishing the counts.
    return table.assign(
        lctn_nm=table.geoid.map({**counties(), "06": "California"}),
        otcm_nm="Ischemic heart disease mortality", year="2019", source="CDC Wonder",
        mx_name=UNITS[0],
    )[[*COLUMNS, "n_imputed", "impute_src"]]  # fmt: skip


# --- Children's respiratory infections (HCAI) --------------------------------


def seer_children(path: Path) -> pd.DataFrame:
    """2019 population aged 0-17 by county, sex and race/ethnicity."""
    table = pd.read_fwf(
        path, header=None, dtype=str,
        colspecs=[(0, 4), (6, 11), (13, 14), (14, 15), (15, 16), (16, 18), (18, 26)],
        names=["year", "geoid", "race", "hispanic", "sex", "age", "population"],
    )  # fmt: skip
    keep = (
        table.year.eq("2019")
        & table.geoid.isin(counties())
        & table.age.astype(int).le(17)
    )
    table = table[keep]
    require_counties(table, "SEER")
    races = {"1": "White", "2": "Black", "3": AIAN, "4": ASIAN}
    hispanic = mapped(table.hispanic, {"0": False, "1": True}, "SEER origin").astype(
        bool
    )
    return add_totals(
        pd.DataFrame({
            "geoid": table.geoid,
            "sex_grp": mapped(table.sex, {"1": "Male", "2": "Female"}, "SEER sex"),
            "race_grp": mapped(table.race, races, "SEER race").mask(hispanic, "Hispanic"),
            "population": table.population.astype(float),
        })
    )  # fmt: skip


def add_totals(table: pd.DataFrame) -> pd.DataFrame:
    """Sum by county, sex and race, adding both sexes and all races."""
    table = pd.concat([table, table.assign(sex_grp="Both")])
    table = pd.concat([table, table.assign(race_grp="Total")])
    return table.groupby(["geoid", "sex_grp", "race_grp"]).sum().reset_index()


def hcai_respiratory(raw: Path, seer: Path) -> pd.DataFrame:
    """Emergency visits and hospital stays. Counts of 1 to 10 are hidden as "<11".

    A hidden count is treated as Poisson with mean 5.5, limited to 1 to 10.
    """
    table = read_text(raw / "ALRI_2019_CS3044.csv")
    k = np.arange(1, 11)
    weight = np.array([5.5**i / math.factorial(i) for i in k])
    mean = np.average(k, weights=weight)
    hidden = table["Number of Cases"].eq("<11")
    count = number(table["Number of Cases"])
    if count.isna().any():
        raise ValueError("HCAI: case counts that are not numbers")
    races = {
        "White": "White", "Black": "Black", "Asian/Pacific Islander": ASIAN,
        "Hispanic": "Hispanic", "Other": "Other",
    }  # fmt: skip
    counts = add_totals(
        pd.DataFrame({
            "geoid": mapped(table.County, {v: k for k, v in counties().items()}, "HCAI County"),
            "sex_grp": table.Sex.where(table.Sex.isin(["Male", "Female"]), "Unknown"),
            "race_grp": mapped(table.Race, races, "HCAI Race"),
            "n_pt": count.mask(hidden, mean),
            "n_var": count.mask(hidden, np.average((k - mean) ** 2, weights=weight)),
            "n_min": count.mask(hidden, 1),
            "n_imputed": hidden.astype(int),
        })
    )  # fmt: skip
    # Unknown sex and "Other" race count toward the totals but have no denominator.
    counts = counts[counts.sex_grp.ne("Unknown") & counts.race_grp.ne("Other")]
    table = counts.merge(
        seer_children(seer), how="left", on=["geoid", "sex_grp", "race_grp"]
    )
    table["q_flag"] = np.select(
        [
            ~table.population.gt(0),
            table.n_imputed.gt(0) & table.n_min.lt(UNRELIABLE_BELOW),
            table.n_pt.lt(UNRELIABLE_BELOW),
        ],
        [3, 1, 2],
        0,
    )
    return add_count_rates(table, "population").assign(
        geolevl="county", lctn_nm=table.geoid.map(counties()), age_grp="0 to 17",
        otcm_nm="Acute lower respiratory infection (children)", year="2019", source="HCAi",
        mx_name=UNITS[1],
    )[COLUMNS]  # fmt: skip


# --- Asthma ------------------------------------------------------------------


def gbd_asthma_incidence(raw: Path) -> pd.DataFrame:
    """California incidence. The 15 to 19 rate serves both children and adults."""
    table = read_text(raw / "IHME_GBD_2019_asthma.csv")
    aggregate = table.age.str.lower().isin(
        ["all ages", "age-standardized", "age-standardised"]
    )
    table = table[table.Measure.eq("Incidence") & table.Metric.eq("Rate") & ~aggregate]
    if table.year.nunique() != 1:
        raise ValueError("GBD: expected incidence rates for one year")
    sexes = {
        "Male": "Male", "Males": "Male", "Female": "Female", "Females": "Female",
        "Both": "Both", "Both sexes": "Both",
    }  # fmt: skip
    age = (
        table.age.replace("12-23 months", "12 to 23 months")
        .str.replace(r"\+ years$", " plus", regex=True)
        .str.replace(r"^(\d+)-(\d+) years$", r"\1 to \2", regex=True)
    )
    rates = pd.DataFrame({
        "geoid": "06", "geolevl": "state", "lctn_nm": "California", "age_grp": age,
        "sex_grp": mapped(table.sex, sexes, "GBD sex"), "race_grp": "Total", "year": table.year,
        "source": "IHMEGBD", "mx_name": UNITS[1], "mx": number(table.value) / 1e5,
        "mx_lower": number(table.lower) / 1e5, "mx_upper": number(table.upper) / 1e5, "q_flag": 0,
    })  # fmt: skip
    ages = load_method()["age_groups"]
    children = {label for _, _, label in ages["IHMEGBDc"]}
    return pd.concat([
        rates[age.isin(children)].assign(otcm_nm="Asthma incidence (children)"),
        rates[~age.isin(children - {"15 to 19"})].assign(otcm_nm="Asthma incidence (adults)"),
    ])  # fmt: skip


def _get_json(url: str, query: dict):
    with urllib.request.urlopen(
        f"{url}?{urllib.parse.urlencode(query)}", timeout=120
    ) as response:
        return json.load(response)


def _download_table(
    path: Path, url: str, query: dict, limit: int, names, records
) -> None:
    """Save every page of an open-data table, so later runs use the same data."""
    logger.info("Downloading %s", url)
    rows: list[dict] = []
    while page := records(
        _get_json(url, {**query, names[0]: limit, names[1]: len(rows)})
    ):
        rows += page
        if len(page) < limit:
            break
    if not rows:
        raise ValueError(f"No rows from {url}")
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False)


CHIS_YEARS = "2021-2022"
CHIS_AGES = {
    "18+ years": "18 plus", "18-64 years": "18 to 64", "65+ years": "65 plus",
    "0-4 years": "0 to 4", "5-17 years": "5 to 17", "0-17 years": "0 to 17",
}  # fmt: skip


def read_chis(raw: Path) -> pd.DataFrame:
    """Published prevalence for every California county and the state."""
    path = raw / "current-asthma-prevalence-by-county-2015-2022_CHIS.csv"
    if not path.exists():
        path = raw / "chis_current_asthma_prevalence.csv"
    if not path.exists():
        _download_table(
            path, "https://data.chhs.ca.gov/api/3/action/datastore_search",
            {"resource_id": "a440b99b-ccc6-473c-bea1-2baf36b05dbe", "q": CHIS_YEARS},
            500, ("limit", "offset"), lambda page: page["result"]["records"],
        )  # fmt: skip
    table = read_text(path).replace("–", "-", regex=True)
    geoids = {v: k for k, v in county_centroids().set_index("geoid").name.items()}
    table["geoid"] = table.COUNTY.map({**geoids, "California": "06"})
    keep = (
        table.YEARS.eq(CHIS_YEARS)
        & table.geoid.notna()
        & table["AGE GROUP"].isin(CHIS_AGES)
    )
    table = table[keep]
    if table.empty or table.duplicated(["geoid", "AGE GROUP"]).any():
        raise ValueError(f"CHIS: no rows, or duplicate rows, for {CHIS_YEARS}")
    limits = table["95% CONFIDENCE INTERVAL"].str.extract(r"([0-9.]+)\s*-\s*([0-9.]+)")
    comment = table.COMMENT.fillna("")
    hidden = comment.eq("Prevalence not available due to unreliable estimate")
    mx = pd.to_numeric(table["CURRENT PREVALENCE"], errors="coerce") / 100
    unstable = comment.str.contains("statistically unstable")
    unknown = set(comment[~hidden & ~unstable & comment.ne("")])
    if unknown:
        logger.warning(
            "CHIS: unknown comments treated as unstable: %s", sorted(unknown)
        )
    return pd.DataFrame({
        "geoid": table.geoid, "age_grp": table["AGE GROUP"].map(CHIS_AGES),
        "mx": mx.mask(hidden), "mx_lower": (limits[0].astype(float) / 100).mask(hidden),
        "mx_upper": (limits[1].astype(float) / 100).mask(hidden),
        "q_flag": np.select([hidden, unstable, mx.isna(), comment.ne("")], [1, 2, 3, 2], 0),
    })  # fmt: skip


def chis_asthma_prevalence(raw: Path) -> pd.DataFrame:
    """Suppressed counties get the mean of the nearest counties, else the state value.

    CDPH hides estimates with a relative standard error of 0.5 or more, so imputed
    values get that error.
    """
    published = read_chis(raw)
    grid = pd.MultiIndex.from_product(
        [[*counties(), "06"], CHIS_AGES.values()], names=["geoid", "age_grp"]
    )
    table = published.set_index(["geoid", "age_grp"]).reindex(grid).reset_index()
    table["q_flag"] = table.q_flag.fillna(3).astype(int)
    donors = published[published.q_flag.isin([0, 2]) & published.mx.notna()]
    need = table[table.q_flag.eq(1) & table.geoid.ne("06")]
    state = donors[donors.geoid.eq("06")].set_index("age_grp").mx
    imputed = impute_nearest(need, donors[donors.geoid.ne("06")], ["age_grp"]).reindex(
        need.index
    )
    from_state = imputed.mx_imp.isna()
    imputed["mx_imp"] = imputed.mx_imp.fillna(need.age_grp.map(state))
    imputed.loc[from_state, "impute_src"] = "California, same age group"
    imputed.loc[imputed.mx_imp.isna(), "impute_src"] = "no donor"
    rows = imputed.index
    table["impute_src"] = imputed.impute_src
    table["n_imputed"] = 0
    table.loc[rows, "n_imputed"] = imputed.mx_imp.notna().astype(int)
    table.loc[rows, "mx"] = imputed.mx_imp
    table.loc[rows, "mx_lower"] = imputed.mx_imp * np.exp(-1.96 * 0.5)
    table.loc[rows, "mx_upper"] = (imputed.mx_imp * np.exp(1.96 * 0.5)).clip(upper=1)
    table.loc[table.mx.isna(), "q_flag"] = 3
    adult = table.age_grp.isin(["18 plus", "18 to 64", "65 plus"])
    return table.assign(
        geolevl=np.where(table.geoid.eq("06"), "state", "county"),
        lctn_nm=table.geoid.map({**counties(), "06": "California"}),
        sex_grp="Both", race_grp="Total", year=CHIS_YEARS, source="CHIS", mx_name=UNITS[2],
        otcm_nm="Current asthma prevalence " + pd.Series(adult).map({True: "(adults)",
                                                                     False: "(children)"}),
    )[[*COLUMNS, "n_imputed", "impute_src"]]  # fmt: skip


def places_asthma_prevalence(raw: Path) -> pd.DataFrame:
    """Adult asthma by tract and county (CDC PLACES 2021 release, 2010 tracts)."""
    parts = []
    for level, dataset, name in (
        (
            "tract",
            "373s-ayzu",
            "Census_Tract_Data_(GIS_Friendly_Format),_2021_release_20260402",
        ),
        (
            "county",
            "pqpp-u99h",
            "Local_Data_for_Better_Health,_County_Data_2021_release_20260402",
        ),
    ):
        path = raw / f"PLACES__{name}.csv"
        if not path.exists():
            fields = ["locationid", "stateabbr", "measureid", "data_value", "data_value_type",
                      "low_confidence_limit", "high_confidence_limit"]  # fmt: skip
            where = "stateabbr='CA' AND measureid='CASTHMA' AND data_value_type='Crude prevalence'"
            _download_table(
                path, f"https://data.cdc.gov/resource/{dataset}.json",
                {"$select": ",".join(fields), "$where": where, "$order": "locationid"},
                50_000, ("$limit", "$offset"), lambda page: page,
            )  # fmt: skip
        table = read_text(path).rename(columns=str.lower)
        table = table[table.stateabbr.eq("CA")]
        if "casthma_crudeprev" in table:  # one row per tract
            limits = table.casthma_crude95ci.str.extract(r"([0-9.]+)\s*,\s*([0-9.]+)")
            values = [
                table.tractfips,
                number(table.casthma_crudeprev),
                limits[0],
                limits[1],
            ]
        else:  # one row per area and measure
            kind = table.measureid.eq("CASTHMA") & table.data_value_type.eq(
                "Crude prevalence"
            )
            table = table[kind]
            values = [table.locationid, number(table.data_value),
                      table.low_confidence_limit, table.high_confidence_limit]  # fmt: skip
        part = pd.concat(values, axis=1, keys=["geoid", "mx", "mx_lower", "mx_upper"])
        part["geoid"] = part.geoid.str.zfill(GEOID_LENGTH[level])
        part = part[part.geoid.str[:5].isin(counties())].assign(geolevl=level)
        place = part.geoid.str[:5].map(counties())
        part["lctn_nm"] = (
            place if level == "county" else place + " tract " + part.geoid.str[5:]
        )
        parts.append(part)
    require_counties(parts[1], "CDC PLACES")
    table = pd.concat(parts, ignore_index=True)
    values = ["mx", "mx_lower", "mx_upper"]
    table[values] = table[values].astype(float) / 100
    return table.assign(
        age_grp="18 plus", sex_grp="Both", race_grp="Total", year="2019", source="CDC Places",
        otcm_nm="Current asthma prevalence (adults)", mx_name=UNITS[2],
        q_flag=np.where(table.mx.isna(), 3, 0),
    )[COLUMNS]  # fmt: skip


def build_rates(
    raw: Path = RAW, seer: Path = SEER, output: Path = OUTPUT
) -> pd.DataFrame:
    """Clean every source and write one file."""
    tables = [
        check(table, name)
        for name, table in (
            ("USALEEP all-cause mortality", usaleep(raw)),
            ("IHME all-cause mortality", ihme_all_cause(raw)),
            ("IHME lung cancer", ihme_lung_cancer(raw)),
            ("CDC WONDER heart disease", wonder_heart_disease(raw)),
            ("CHIS asthma", chis_asthma_prevalence(raw)),
            ("HCAI respiratory infections", hcai_respiratory(raw, seer)),
            ("GBD asthma incidence", gbd_asthma_incidence(raw)),
            ("CDC PLACES asthma", places_asthma_prevalence(raw)),
        )
    ]
    combined = check(pd.concat(tables, ignore_index=True), "All outcomes")
    combined = combined[[*COLUMNS, "n_imputed", "impute_src"]]
    combined["n_imputed"] = combined.n_imputed.astype("Int64")
    output.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(output, index=False, na_rep="NA")
    logger.info("Wrote %s", output)
    return combined
