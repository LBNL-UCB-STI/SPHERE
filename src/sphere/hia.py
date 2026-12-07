"""Person-level health impact calculation (port of scripts/04_hia/hia_person.R).

For a comparison (reference -> test), with m a baseline rate and dx_i the change
in concentration for person i:

    dY    = m * sum_i(1 - exp(-beta * dx_i))      change in cases, test - reference
    B_ref = m * sum_i(1 - exp(-beta * x_ref_i))   cases attributable to the reference

A "counterfactual" reference gives the burden of the test scenario: x_ref is 0
and dx = max(test - counterfactual, 0). Negative dY means fewer cases.

Each simulation uses one beta for everyone and one draw per baseline rate.
Results are summed within each simulation before medians, intervals and ratios.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from functools import lru_cache
from importlib.resources import files
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

logger = logging.getLogger(__name__)

COUNTERFACTUAL = "counterfactual"
GEOID_LENGTH = {"state": 2, "county": 5, "tract": 11, "block_group": 12, "block": 15}
ANALYSIS_GEOS = ("tract", "block_group", "block")
OUTCOME_COLUMNS = [
    "geoid", "geolevl", "age_grp", "sex_grp", "race_grp", "otcm_nm", "year",
    "source", "mx", "mx_lower", "mx_upper", "q_flag",
]  # fmt: skip
MATRIX_VALUES = 5_000_000  # values per simulation matrix

# (run_id, rr_key, rate keys, draw keys, n_sim, seed) -> (beta z, rate z per rate key)
DrawFunction = Callable[..., tuple[np.ndarray, np.ndarray]]


@lru_cache
def load_method() -> dict:
    method = yaml.safe_load(files("sphere").joinpath("method.yaml").read_text("utf-8"))
    method["relative_risks"] = {
        (exposure, outcome): {
            name: np.log(rr) / increment
            for name, rr in (("central", central), ("lower", lower), ("upper", upper))
        }
        for exposure, outcome, central, lower, upper, increment in method[
            "relative_risks"
        ]
    }
    return method


def read_outcomes(path: str | Path) -> pd.DataFrame:
    """Read the combined baseline rates and check what the calculation relies on."""
    text = dict.fromkeys(
        ["geoid", "geolevl", "age_grp", "sex_grp", "race_grp", "otcm_nm", "year",
         "source", "imputed_from"],
        str,
    )  # fmt: skip
    outcomes = pd.read_csv(path, dtype=text, na_values=["NA"], low_memory=False)
    missing = [c for c in OUTCOME_COLUMNS if c not in outcomes]
    if missing:
        raise ValueError(f"Baseline outcomes are missing columns {missing}: {path}")
    if outcomes[["geoid", "age_grp", "q_flag"]].isna().any(axis=None):
        raise ValueError(
            "Baseline outcomes need geoid, age_grp and q_flag in every row"
        )
    if (outcomes.geoid.str.len() != outcomes.geolevl.map(GEOID_LENGTH)).any():
        raise ValueError("Baseline outcome geoids do not match their geolevl")
    if (outcomes.mx.isna() & outcomes.q_flag.ne(3)).any() or outcomes.mx.lt(0).any():
        raise ValueError("Baseline outcomes have missing or negative rates")
    key = ["geoid", "age_grp", "sex_grp", "race_grp", "otcm_nm", "source", "year"]
    if outcomes.duplicated(key).any():
        raise ValueError("Baseline outcomes have duplicate strata")
    return outcomes


def numpy_draws(run_id, rr_key, rate_keys, draw_keys, n_sim, seed):
    """Standard-normal draws that depend on the run and pollutant, never the comparison."""
    codes = [ord(c) for c in f"{run_id} {rr_key}"]
    rng = np.random.default_rng(
        seed + sum(code * i for i, code in enumerate(codes, start=1))
    )
    beta = rng.standard_normal(n_sim)
    unique, index = np.unique(draw_keys, return_inverse=True)
    return beta, rng.standard_normal((len(unique), n_sim))[index]


def _draw_keys(rates: pd.DataFrame) -> np.ndarray:
    """Copies of one imputed rate share a draw, other rates have their own."""
    keys = []
    for row in rates.itertuples():
        stratum = row.rate_key.split("|", 1)[1]
        source = getattr(row, "imputed_from", None)
        if isinstance(source, str) and source:
            keys.append(f"from|{source}|{stratum}")
        elif row.q_flag == 1:
            values = "|".join(f"{v:.12g}" for v in (row.mx, row.mx_lower, row.mx_upper))
            keys.append(f"imp|{row.rate_geoid[:2]}|{stratum}|{values}")
        else:
            keys.append(row.rate_key)
    return np.array(keys, dtype=str)


def _rowsum(values: np.ndarray, codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(codes, kind="stable")
    unique, start = np.unique(codes[order], return_index=True)
    return unique, np.add.reduceat(values[order], start, axis=0)


def _quantiles(values: np.ndarray, probabilities: list[float]) -> np.ndarray:
    missing = np.isnan(values)
    if not missing.any():
        return np.quantile(values, probabilities, axis=1)
    result = np.full((len(probabilities), len(values)), np.nan)
    valid = ~missing.all(axis=1)
    if valid.any():
        result[:, valid] = np.nanquantile(values[valid], probabilities, axis=1)
    return result


def _divide(top, bottom, where):
    return np.divide(top, bottom, out=np.full(np.shape(top), np.nan), where=where)


def _summarize(change, total, reference, points: pd.DataFrame) -> pd.DataFrame:
    """Summaries of summed draws (rows = groups, columns = simulations)."""
    low, p25, median, p75, high = _quantiles(change, [0.025, 0.25, 0.5, 0.75, 0.975])
    of_cases = _quantiles(_divide(100 * change, total, total > 0), [0.025, 0.5, 0.975])
    # Negative beta draws give a negative reference burden and are still valid.
    of_reference = _quantiles(
        _divide(100 * change, reference, reference != 0), [0.025, 0.5, 0.975]
    )
    attributable = _quantiles(reference, [0.025, 0.5, 0.975])
    people, y_pt, ref_pt = (points[c].to_numpy(float) for c in ("P", "y_pt", "ref_pt"))
    per_100k = 1e5 / people
    return pd.DataFrame(
        {
            "P": points["P"].to_numpy(),
            "delta_x_mean": points["dx"].to_numpy() / people,
            "y_central_pt": y_pt,
            "y_central": median,
            "y_lower": low,
            "y_upper": high,
            "y_p25": p25,
            "y_p75": p75,
            "rate_per_100k": median * per_100k,
            "rate_per_100k_low": low * per_100k,
            "rate_per_100k_high": high * per_100k,
            "rate_per_100k_p25": p25 * per_100k,
            "rate_per_100k_p75": p75 * per_100k,
            "prob_increase": (change > 0).mean(axis=1),
            "prob_decrease": (change < 0).mean(axis=1),
            "pct_of_cases": of_cases[1],
            "pct_of_cases_lower": of_cases[0],
            "pct_of_cases_upper": of_cases[2],
            "attrib_ref_pt": ref_pt,
            "attrib_ref": attributable[1],
            "attrib_ref_lower": attributable[0],
            "attrib_ref_upper": attributable[2],
            "pct_change_attrib": of_reference[1],
            "pct_change_attrib_lower": of_reference[0],
            "pct_change_attrib_upper": of_reference[2],
            "pct_change_attrib_pt": _divide(100 * y_pt, ref_pt, ref_pt != 0),
        }
    )


def _match_rates(cells, outcome, rate_keys, strata) -> pd.DataFrame:
    """Attach baseline rates. People without a rate for their race get the Total rate."""
    columns = ["mx", "mx_lower", "mx_upper", "q_flag", "outcome_year"]
    if "imputed_from" in outcome:
        columns.append("imputed_from")
    rates = outcome.rename(columns={"geoid": "rate_geoid", "year": "outcome_year"})
    matched = cells.merge(
        rates[rate_keys + columns], on=rate_keys, how="left", validate="many_to_one"
    )
    matched["rate_fallback"] = False
    missing = matched.mx.isna()
    if "race_grp" in strata and missing.any():
        keys = [k for k in rate_keys if k != "race_grp"]
        total = rates.loc[rates.race_grp.eq("Total"), keys + columns]
        filled = (
            matched[missing]
            .drop(columns=columns)
            .merge(total, on=keys, how="left", validate="many_to_one")
            .assign(rate_fallback=True)
        )
        matched = pd.concat([matched[~missing], filled], ignore_index=True)
    return matched


def run_outcome(
    people: pd.DataFrame,
    outcomes: pd.DataFrame,
    run: dict,
    pollutant: str,
    *,
    burden: bool,
    analysis_geo: str,
    n_sim: int,
    seed: int,
    draws: DrawFunction = numpy_draws,
) -> dict[str, pd.DataFrame] | None:
    """Run one outcome and pollutant.

    ``people`` has geoid (analysis geography), age, sex_grp, race_grp, n (number of
    people), x_base and x_delta.
    """
    method = load_method()
    tag = f"[{run['run_id']} | {pollutant}]"
    rr_key = method["pollutants"][pollutant]["rr_key"]
    beta = method["relative_risks"].get((rr_key, run["outcome"]))
    if beta is None:
        return None

    outcome = outcomes[
        outcomes.otcm_nm.eq(run["outcome"])
        & outcomes.source.eq(run["source"])
        & outcomes.geolevl.eq(run["geolevl"])
        & outcomes.q_flag.isin(run["q_flags"])
        & outcomes.age_grp.ne("All ages")
    ]
    strata = [s for s in run["strata"] if outcome[s].nunique() > 1]
    if "sex_grp" not in strata:
        outcome = outcome[outcome.sex_grp.eq("Both")]
    if "race_grp" not in strata:
        outcome = outcome[outcome.race_grp.eq("Total")]
    if outcome.empty:
        logger.warning("%s No baseline rates, skipping.", tag)
        return None

    # People in the outcome's age range, one row per cell and exposure
    age_group = {
        age: label
        for first, last, label in method["age_groups"][run["ages"]]
        for age in range(first, last + 1)
        if age >= method["minimum_age"].get(run["outcome"], 0)
    }
    selected = (
        people.age.isin(list(age_group))
        & people.x_base.notna()
        & people.x_delta.notna()
    )
    keep = ["geoid", *strata, "x_base", "x_delta", "n"]
    exposure = people.loc[selected, keep].assign(
        age_grp=people.loc[selected, "age"].map(age_group)
    )
    if exposure.empty:
        logger.warning("%s No people in the age range, skipping.", tag)
        return None
    group = ["geoid", "age_grp", *strata]
    exposure = exposure.groupby(
        [*group, "x_base", "x_delta"], as_index=False, observed=True
    )["n"].sum()
    exposure["geoid"] = exposure.geoid.astype(str)
    exposure["dx"] = exposure.n * exposure.x_delta
    exposure["bx"] = exposure.n * exposure.x_base
    exposure["S_dy"] = -exposure.n * np.expm1(-beta["central"] * exposure.x_delta)
    exposure["S_ref"] = -exposure.n * np.expm1(-beta["central"] * exposure.x_base)
    cells = (
        exposure.groupby(group, as_index=False)[["n", "bx", "dx", "S_dy", "S_ref"]]
        .sum()
        .rename(columns={"n": "P"})
    )
    cells["rate_geoid"] = cells.geoid.str[: GEOID_LENGTH[run["geolevl"]]]
    rate_keys = ["rate_geoid", "age_grp", *strata]
    cells = _match_rates(cells, outcome, rate_keys, strata)
    everyone = cells.P.sum()
    cells = cells[cells.mx.notna()].sort_values(group).reset_index(drop=True)
    excluded = everyone - cells.P.sum()
    if excluded:
        logger.warning(
            "%s %s people (%.1f%%) have no baseline rate.",
            tag, f"{excluded:,}", 100 * excluded / everyone,
        )  # fmt: skip
    if cells.empty:
        return None

    race = (
        cells.race_grp.where(~cells.rate_fallback, "Total")
        if "race_grp" in strata
        else None
    )
    cells["rate_key"] = (
        cells[rate_keys]
        .assign(**({"race_grp": race} if race is not None else {}))
        .agg("|".join, axis=1)
    )
    cells["tract"] = cells.geoid.str[:11]
    cells["county"] = cells.geoid.str[:5]
    cells["y_pt"] = cells.mx * cells.S_dy
    cells["ref_pt"] = cells.mx * cells.S_ref
    cells["cell"] = np.arange(len(cells))
    exposure = exposure.merge(cells[[*group, "cell"]], on=group).sort_values(
        "cell", kind="stable"
    )

    # Simulations: one beta and one set of baseline rates per column
    rates = cells.drop_duplicates("rate_key").reset_index(drop=True)
    rate_index = pd.Index(rates.rate_key).get_indexer(cells.rate_key)
    z_beta, z_rate = draws(
        run["run_id"],
        rr_key,
        rates.rate_key.to_numpy(str),
        _draw_keys(rates),
        n_sim,
        seed,
    )
    betas = beta["central"] + z_beta * (beta["upper"] - beta["lower"]) / (2 * 1.96)
    bounds = rates[["mx", "mx_lower", "mx_upper"]].to_numpy(float)
    has_interval = (bounds > 0).all(axis=1)
    log_sd = np.zeros(len(rates))
    log_sd[has_interval] = np.log(bounds[has_interval, 2] / bounds[has_interval, 1]) / (
        2 * 1.96
    )
    rate_draws = bounds[:, [0]] * np.exp(log_sd[:, None] * z_rate)

    groups = ["age_grp", "geoid", "tract", "county", "rate_geoid", *strata]
    if analysis_geo == "tract":
        groups.remove("tract")
    if run["geolevl"] == "tract":
        groups.remove("rate_geoid")
    groups = [g for g in groups if cells[g].nunique() > 1]
    factors = {g: pd.factorize(cells[g], sort=True) for g in groups}
    points = {
        g: cells.groupby(factors[g][0])[["P", "dx", "y_pt", "ref_pt"]].sum()
        for g in groups
    }
    sums = {g: np.zeros((3, len(factors[g][1]), n_sim)) for g in groups if g != "geoid"}
    overall = np.zeros((3, 1, n_sim))
    write_cells = analysis_geo != "block"
    cell_bounds = np.full((2, len(cells)), np.nan)
    geo_parts = []

    # Chunks hold whole geoids, so each geoid is summarized once its chunk is done.
    count = exposure.n.to_numpy(float)
    x_base, x_delta = exposure.x_base.to_numpy(), exposure.x_delta.to_numpy()
    cell_start = np.append(np.searchsorted(exposure.cell, cells.cell), len(exposure))
    geo_first = np.flatnonzero(~cells.geoid.duplicated())
    chunk = cell_start[geo_first] // max(250, MATRIX_VALUES // n_sim)
    starts = np.append(geo_first[np.unique(chunk, return_index=True)[1]], len(cells))
    for first, last in pairwise(starts):
        rows = slice(cell_start[first], cell_start[last])
        offsets = cell_start[first:last] - cell_start[first]

        def attributable(x, rows=rows, offsets=offsets):
            fraction = -np.expm1(-np.outer(x[rows], betas))
            return np.add.reduceat(count[rows, None] * fraction, offsets, axis=0)

        rate = rate_draws[rate_index[first:last]]
        change = rate * attributable(x_delta)
        total = rate * cells.P.to_numpy(float)[first:last, None]
        reference = np.zeros_like(change) if burden else rate * attributable(x_base)
        stacked = np.stack([change, total, reference])
        overall += stacked.sum(axis=1, keepdims=True)
        if write_cells:
            cell_bounds[:, first:last] = _quantiles(change, [0.025, 0.975])
        for name in groups:
            codes = factors[name][0][first:last]
            summed = [_rowsum(part, codes) for part in stacked]
            levels = summed[0][0]
            if name == "geoid":
                geo_parts.append(
                    _summarize(*(s for _, s in summed), points[name].loc[levels])
                )
            else:
                for total_sum, (_, part) in zip(sums[name], summed):
                    total_sum[levels] += part

    meta = {
        "run_id": run["run_id"],
        "run_label": run["label"],
        "otcm_nm": run["outcome"],
        "rate_source": run["source"],
        "geolevl": run["geolevl"],
        "strata_used": " + ".join(
            ["Age", *({"sex_grp": "Sex", "race_grp": "Race"}[s] for s in strata)]
        ),
        "pollutant": pollutant,
        "rr_key": rr_key,
        "counterfactual": method["pollutants"][pollutant]["counterfactual"]
        if burden
        else np.nan,
        "q_flags": ",".join(map(str, run["q_flags"])),
        "n_sim": n_sim,
        "analysis_geo": analysis_geo,
    }

    def labeled(table: pd.DataFrame) -> pd.DataFrame:
        labels = pd.DataFrame(meta, index=range(len(table)))
        return pd.concat([labels, table.reset_index(drop=True)], axis=1)

    total_points = cells[["P", "dx", "y_pt", "ref_pt"]].sum().to_frame().T
    result = {
        "totals": labeled(
            _summarize(*overall, total_points).assign(
                pct_pop_excluded=100 * excluded / everyone
            )
        )
    }
    names = {"age_grp": "age", "geoid": "geo", "rate_geoid": "rate_geo",
             "race_grp": "race", "sex_grp": "sex"}  # fmt: skip
    for name in groups:
        if name == "geoid":
            table = pd.concat(geo_parts, ignore_index=True)
        else:
            table = _summarize(*sums[name], points[name])
        table.insert(0, name, np.asarray(factors[name][1]))
        result[f"by_{names.get(name, name)}"] = labeled(table)
    if write_cells:
        details = cells[
            [*group, "rate_geoid", "P", "mx", "mx_lower", "mx_upper", "q_flag",
             "outcome_year", "rate_fallback", "tract", "county"]
        ].assign(
            x_base=cells.bx / cells.P,
            x_delta=cells.dx / cells.P,
            y_total_central=cells.mx * cells.P,
            af_ref_central=cells.S_ref / cells.P,
            af_delta_central=cells.S_dy / cells.P,
            attrib_ref_pt=cells.ref_pt,
            y_central=cells.y_pt,
            y_lower=cell_bounds[0],
            y_upper=cell_bounds[1],
        )  # fmt: skip
        result["cells_long"] = labeled(details)
    return result


def run_comparisons(
    people: pd.DataFrame,
    exposures: dict[tuple[str, str], pd.DataFrame],
    comparisons: list[tuple[str, str]],
    outcomes: pd.DataFrame,
    output_dir: str | Path,
    *,
    analysis_geo: str = "tract",
    n_sim: int = 1000,
    seed: int = 2024,
    runs: list[dict] | None = None,
    draws: DrawFunction = numpy_draws,
) -> pd.DataFrame:
    """Run every (reference, test) pair and source, and write SPHERE_R's result tables.

    ``people`` has block geoid, age, sex_grp and race_grp. Each ``exposures`` table,
    keyed by (scenario, source), has one pollutant column per entry in method.yaml
    and the same row order as ``people``.
    """
    if analysis_geo not in ANALYSIS_GEOS:
        raise ValueError(f"analysis_geo must be one of {ANALYSIS_GEOS}")
    method = load_method()
    runs = method["runs"] if runs is None else runs
    strata = sorted({s for run in runs for s in run["strata"]})
    base = people[["age", *strata]].assign(
        geoid=people.geoid.str[: GEOID_LENGTH[analysis_geo]].astype("category")
    )
    if "race_grp" in strata:
        base["race_grp"] = base.race_grp.fillna("Other")  # gets the Total rate
    all_totals = []
    for reference, test in comparisons:
        burden = reference == COUNTERFACTUAL
        available = {
            scenario: [source for s, source in exposures if s == scenario]
            for scenario in (reference, test)
        }
        sources = [s for s in available[test] if burden or s in available[reference]]
        if not sources:
            raise ValueError(f"No exposure source to compare {reference} with {test}")
        for source in sources:
            tables: dict[str, list[pd.DataFrame]] = {}
            for pollutant, settings in method["pollutants"].items():
                after = exposures[test, source][pollutant].to_numpy(float)
                if burden:
                    x_base = np.where(np.isnan(after), np.nan, 0.0)
                    x_delta = np.maximum(after - settings["counterfactual"], 0)
                else:
                    x_base = exposures[reference, source][pollutant].to_numpy(float)
                    x_delta = after - x_base
                # Identical people are counted once and weighted by their number.
                exposed = (
                    base.assign(x_base=x_base, x_delta=x_delta)
                    .groupby(
                        ["geoid", "age", *strata, "x_base", "x_delta"], observed=True
                    )
                    .size()
                    .reset_index(name="n")
                )
                for run in runs:
                    result = run_outcome(
                        exposed, outcomes, run, pollutant, burden=burden,
                        analysis_geo=analysis_geo, n_sim=n_sim, seed=seed, draws=draws,
                    )  # fmt: skip
                    for name, table in (result or {}).items():
                        tables.setdefault(name, []).append(table)
            if not tables:
                raise ValueError(f"No results for {reference} -> {test} ({source})")
            comparison = f"{reference}_vs_{test}"
            folder = Path(output_dir) / comparison / source
            folder.mkdir(parents=True, exist_ok=True)
            labels = {
                "analysis": "burden" if burden else "impact",
                "comparison": comparison,
                "source": source,
                "reference": reference,
                "test": test,
            }
            for name, parts in tables.items():
                table = pd.concat(parts, ignore_index=True)
                for position, (column, value) in enumerate(labels.items()):
                    table.insert(position, column, value)
                table.to_csv(folder / f"{name}.csv", index=False, na_rep="NA")
                if name == "totals":
                    all_totals.append(table)
            logger.info("Wrote %s", folder)
    totals = pd.concat(all_totals, ignore_index=True)
    totals.to_csv(Path(output_dir) / "totals_all.csv", index=False, na_rep="NA")
    return totals
