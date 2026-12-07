"""Compare two result folders, and test how well neighbors predict CHIS asthma rates.

Ported from scripts/tools. Results of the scripts that came before SPHERE_R
("legacy" in compare_hia_runs.R) are not supported.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from sphere import rates
from sphere.hia import GEOID_LENGTH

KEYS = ["comparison", "source", "run_id", "pollutant"]
SETTINGS = ["otcm_nm", "rate_source", "geolevl", "strata_used", "q_flags", "rr_key",
            "counterfactual", "n_sim", "analysis_geo"]  # fmt: skip
TEXT = dict.fromkeys(
    [
        "geoid",
        "tract",
        "county",
        "rate_geoid",
        "source",
        "reference",
        "test",
        "q_flags",
    ],
    str,
)
FLAG_PERCENT, FLAG_MIN_CASES = (
    10,
    0.01,
)  # areas flagged when cases differ by more than this


def read_results(folder: Path, name: str) -> pd.DataFrame:
    paths = sorted(Path(folder).glob(f"*_vs_*/*/{name}.csv"))
    if not paths:
        raise FileNotFoundError(f"No {name}.csv results in {folder}")
    return pd.concat([pd.read_csv(p, dtype=TEXT, low_memory=False) for p in paths])


def _areas(folder: Path, level: str) -> pd.DataFrame:
    """Point estimates by area. They add up across areas and have no sampling noise."""
    table = read_results(folder, "by_geo")
    if table.geoid.str.len().lt(GEOID_LENGTH[level]).any():
        raise ValueError(f"{folder} has no {level} results")
    table["geoid"] = table.geoid.str[: GEOID_LENGTH[level]]
    return table.groupby([*KEYS, "geoid"])[["P", "y_central_pt"]].sum()


def compare_runs(a: Path, b: Path, output: Path, level: str = "tract") -> pd.DataFrame:
    """Write settings, totals, area and summary tables plus charts. Returns the totals."""
    totals = [read_results(folder, "totals").set_index(KEYS) for folder in (a, b)]
    if not len(totals[0].index.intersection(totals[1].index)):
        raise ValueError("The two folders have no results in common")
    output.mkdir(parents=True, exist_ok=True)

    settings = pd.concat(
        [
            t.reset_index().drop_duplicates(["run_id", "pollutant"])
            .set_index(["run_id", "pollutant"])[SETTINGS].astype(str).stack()
            for t in totals
        ],
        axis=1, keys=["a", "b"],
    ).rename_axis(["run_id", "pollutant", "setting"])  # fmt: skip
    settings["differs"] = settings.a.ne(settings.b) & settings.notna().all(axis=1)
    settings.to_csv(output / "settings_compare.csv")

    values = ["P", "y_central_pt", "y_central", "y_lower", "y_upper", "pct_of_cases",
              "pct_change_attrib"]  # fmt: skip
    t = totals[0][["otcm_nm", *values]].join(totals[1][values], lsuffix="_a", rsuffix="_b",
                                              how="inner")  # fmt: skip
    t["diff"] = t.y_central_b - t.y_central_a
    t["pct_diff"] = 100 * t["diff"] / t.y_central_a.abs()
    t["pt_pct_diff"] = (
        100 * (t.y_central_pt_b - t.y_central_pt_a) / t.y_central_pt_a.abs()
    )
    t["P_pct_diff"] = 100 * (t.P_b - t.P_a) / t.P_a
    t["ui_overlap"] = t.y_lower_b.le(t.y_upper_a) & t.y_lower_a.le(t.y_upper_b)
    t["b_in_a_ui"] = t.y_central_b.between(t.y_lower_a, t.y_upper_a)
    t.to_csv(output / "totals_compare.csv")

    areas = _areas(a, level).join(
        _areas(b, level), lsuffix="_a", rsuffix="_b", how="outer"
    )
    areas = areas[areas.index.droplevel("geoid").isin(t.index)]
    areas["y_pt_pct"] = 100 * (areas.y_central_pt_b / areas.y_central_pt_a - 1)
    negative = areas.y_central_pt_a < 0
    areas["y_pt_pct"] = areas.y_pt_pct.mask(
        negative, -areas.y_pt_pct
    )  # relative to |A|
    for side in "ab":
        areas[f"rate_pt_{side}"] = (
            1e5 * areas[f"y_central_pt_{side}"] / areas[f"P_{side}"]
        )
    large = areas.y_central_pt_a.abs().ge(FLAG_MIN_CASES) & areas.y_central_pt_b.notna()
    areas["flagged"] = large & areas.y_pt_pct.abs().gt(FLAG_PERCENT)
    areas.to_csv(output / "geo_compare.csv")

    def summarize(g):
        both = g[["P_a", "P_b"]].notna().all(axis=1)
        big = g[large.loc[g.index]]
        return pd.Series({
            "n_areas_both": both.sum(), "n_only_a": g.P_b.isna().sum(),
            "n_only_b": g.P_a.isna().sum(), "n_P_differs": (g.P_b - g.P_a).abs().gt(0.5).sum(),
            "r_rate": g.rate_pt_a.corr(g.rate_pt_b),
            "rho_rate": g.rate_pt_a.rank().corr(g.rate_pt_b.rank()),
            "median_ratio_y_pt": (big.y_central_pt_b / big.y_central_pt_a).median(),
            "median_abs_pct": big.y_pt_pct.abs().median(), "n_flagged": g.flagged.sum(),
        })  # fmt: skip

    areas.groupby(KEYS).apply(summarize).to_csv(output / "summary_by_run.csv")
    _plot(t, areas, output, level)
    return t


def _plot(totals: pd.DataFrame, areas: pd.DataFrame, output: Path, level: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for (comparison, pollutant), table in totals.groupby(["comparison", "pollutant"]):
        runs = table.index.unique("run_id")
        figure, axes = plt.subplots(
            len(runs),
            2,
            figsize=(10, 2.8 * len(runs)),
            squeeze=False,
            layout="constrained",
        )
        for run, (left, right) in zip(runs, axes, strict=True):
            rows = table.xs(run, level="run_id")
            sources = rows.index.get_level_values("source")
            for offset, side, color in ((-0.2, "a", "0.65"), (0.2, "b", "#67000d")):
                center = rows[f"y_central_{side}"]
                error = [
                    center - rows[f"y_lower_{side}"],
                    rows[f"y_upper_{side}"] - center,
                ]
                left.bar(np.arange(len(rows)) + offset, center, 0.38, yerr=np.abs(error),
                         color=color, label=side.upper())  # fmt: skip
            left.set_xticks(range(len(rows)), sources)
            left.set_title(f"{run}: {rows.otcm_nm.iloc[0]}", fontsize=9)
            left.set_ylabel("Cases, 95% UI")
            points = areas.xs((comparison, run, pollutant),
                              level=["comparison", "run_id", "pollutant"])  # fmt: skip
            right.scatter(points.rate_pt_a, points.rate_pt_b, s=4,
                          c=np.where(points.flagged, "#cb181d", "0.3"))  # fmt: skip
            right.axline((0, 0), slope=1, color="0.5", linestyle="--", linewidth=1)
            right.set(xlabel="A", ylabel="B")
            right.set_title(f"Cases per 100,000 by {level}. Red: differs by more than "
                            f"{FLAG_PERCENT}%", fontsize=9)  # fmt: skip
        axes[0, 0].legend()
        figure.suptitle(f"{comparison}, {pollutant}")
        figure.savefig(output / f"{comparison}_{pollutant}.png", dpi=150)
        plt.close(figure)


def check_chis_imputation(raw: Path = rates.RAW) -> pd.DataFrame:
    """Predict each published child asthma rate from its neighbors, and from the state.

    Errors are in percentage points. The method with smaller errors is the better
    way to fill suppressed counties.
    """
    table = rates.read_chis(raw)
    table = table[
        table.age_grp.eq("0 to 17") & table.q_flag.isin([0, 2]) & table.mx.notna()
    ]
    state = table.mx[table.geoid.eq("06")].item()
    table = table[table.geoid.ne("06")]
    predicted = rates.impute_nearest(table, table, ["age_grp"]).mx_imp
    errors = (
        pd.DataFrame({"state": state - table.mx, "nearest": predicted - table.mx}) * 100
    )
    groups = {
        "All published counties": errors,
        "Reliable only": errors[table.q_flag.eq(0)],
        "Bay Area": errors[table.geoid.isin(rates.counties())],
    }
    return pd.DataFrame({
        name: {
            "n": len(e),
            **{f"{stat}_{method}": value for method in e for stat, value in (
                ("bias", e[method].mean()), ("mae", e[method].abs().mean()),
                ("rmse", (e[method] ** 2).mean() ** 0.5))},
            "nearest_closer": (e.nearest.abs() < e.state.abs()).mean(),
        }
        for name, e in groups.items()
    }).T  # fmt: skip
