"""Maps of the baseline health rates and the results. Start with ``sphere app``.

Ported from the Shiny app in app/. Run it from the folder that holds data/ and results/.
"""

from __future__ import annotations

import re
from itertools import pairwise
from pathlib import Path

import matplotlib
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
import pydeck as pdk
import streamlit as st
import yaml

from sphere.geography import read_boundaries
from sphere.hia import GEOID_LENGTH, load_method
from sphere.rates import OUTPUT, RACES, SEXES, counties

GRAY = "#b3b3b3"
BLUE, RED = "#08306b", "#67000d"
QUALITY = {0: "Reliable", 1: "Imputed", 2: "Unstable", 3: "No estimate"}
TEXT = dict.fromkeys(["geoid", "county", "tract", "source", "reference", "test"], str)


def short(value, sign=""):
    """Three significant digits, without 3.39e+03 for large values."""
    return f"{value:{sign},.{'0f' if abs(value) >= 100 else '3g'}}"


def age_limits(label: str) -> tuple[float, float]:
    """First and last age of a band, such as "15 to 24", "<1 year" or "85 plus"."""
    numbers = [int(n) for n in re.findall(r"\d+", label)]
    if label.startswith("<"):
        return -1, numbers[0] - 1
    return numbers[0], np.inf if "plus" in label else numbers[-1]


def color_scale(values, kind="sequential", root=True, cap=0.99):
    """Hex colors and legend entries. Values past the cap get the end color."""
    values = pd.Series(values, dtype=float)
    known = values.dropna()
    if kind == "probability":
        low, high, root = 0, 1, False
        colors = ["white", BLUE]
    else:
        size = known.abs()[known != 0]
        high = size.quantile(cap) if len(size) else 1
        low = -high if kind == "diverging" else 0
        colors = [BLUE, "white", RED] if kind == "diverging" else ["white", RED]
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "", colors, N=257
    )  # odd, so 0 is white

    def position(x):
        bend = (lambda v: np.sign(v) * np.sqrt(np.abs(v))) if root else (lambda v: v)
        return (bend(np.clip(x, low, high)) - bend(low)) / (bend(high) - bend(low))

    if root:
        steps = np.linspace(np.sign(low) * abs(low) ** 0.5, high**0.5, 5)
        steps = np.sign(steps) * steps**2
    else:
        steps = np.linspace(low, high, 5)
    paint = [mcolors.to_hex(cmap(position(v))) if pd.notna(v) else GRAY for v in values]
    return paint, [(short(v), mcolors.to_hex(cmap(position(v)))) for v in steps]


def rate_colors(values, quintiles=True):
    values = pd.Series(values, dtype=float)
    cmap = matplotlib.colormaps["viridis"]
    known = values.dropna()
    if known.nunique() < 2:
        color = mcolors.to_hex(cmap(0.5))
        legend = [(short(v), color) for v in known[:1]]
        return [color if pd.notna(v) else GRAY for v in values], legend
    edges = np.unique(known.quantile(np.linspace(0, 1, 6)))
    if quintiles and len(edges) > 2:
        bins = np.clip(
            np.searchsorted(edges, values, side="right") - 1, 0, len(edges) - 2
        )
        share = bins / (len(edges) - 2)
        legend = [
            (f"{short(a)} to {short(b)}", mcolors.to_hex(cmap(i / (len(edges) - 2))))
            for i, (a, b) in enumerate(pairwise(edges))
        ]
    else:
        share = (values - known.min()) / (known.max() - known.min())
        legend = [
            (short(v), mcolors.to_hex(cmap(i / 4)))
            for i, v in enumerate(np.linspace(known.min(), known.max(), 5))
        ]
    paint = [
        mcolors.to_hex(cmap(float(s))) if pd.notna(v) else GRAY
        for s, v in zip(share, values, strict=True)
    ]
    return paint, legend


@st.cache_resource(show_spinner="Loading map shapes")
def shapes(level: str):
    if level == "state":  # a state rate applies to the whole study area
        table = shapes("county").dissolve().assign(geoid="06", place="California")
    else:
        table = read_boundaries(level, map_layer=True).rename(
            columns={"GEOID": "geoid"}
        )
        table["place"] = table.geoid.str[:5].map(counties())
    return table[["geoid", "place", "geometry"]]


@st.cache_data(show_spinner="Reading results")
def read_csv(path: Path, modified: float) -> pd.DataFrame:
    return pd.read_csv(path, dtype=TEXT, low_memory=False)


def load(path: Path) -> pd.DataFrame:
    return read_csv(path, path.stat().st_mtime)


def draw(table, level, paint, legend, title, tooltip):
    """Map with a legend. ``table`` has geoid, and the tooltip's columns as text."""
    table = table.assign(
        fill=[[*(int(c[i : i + 2], 16) for i in (1, 3, 5)), 225] for c in paint]
    )
    layer = pdk.Layer(
        "GeoJsonLayer", table.__geo_interface__, pickable=True, auto_highlight=True,
        get_fill_color="properties.fill", line_width_min_pixels=0.5, stroked=True,
        get_line_color=[77, 77, 77] if level in ("county", "state") else "properties.fill",
    )  # fmt: skip
    view = pdk.ViewState(latitude=37.8, longitude=-122.2, zoom=7.6)
    st.pydeck_chart(
        pdk.Deck(
            [layer],
            initial_view_state=view,
            map_style="light",
            tooltip={"html": tooltip},
        ),
        height=620,
    )
    swatch = (
        "<span style='background:{};border:1px solid #999;padding:0 .7em'></span> {}"
    )
    items = [swatch.format(color, label) for label, color in legend]
    items.append(swatch.format(GRAY, "No estimate"))
    st.html(f"<b>{title}</b><br>" + " &nbsp; ".join(items))


def number(values: pd.Series) -> pd.Series:
    return values.map(lambda v: "no value" if pd.isna(v) else short(v))


def baseline_tab() -> None:
    if not OUTPUT.exists():
        st.info(f"{OUTPUT} not found. Run 'sphere rates' first.")
        return
    side, main = st.columns([1, 3])
    table = load(OUTPUT)
    with side:
        outcome = st.selectbox("Health outcome", sorted(table.otcm_nm.unique()))
        table = table[table.otcm_nm.eq(outcome)]
        dataset = table.source + " · " + table.geolevl + " · " + table.year.astype(str)
        choice = st.selectbox("Source · geography · year", sorted(dataset.unique()))
        # The health calculation skips ages below the outcome's minimum.
        minimum = load_method()["minimum_age"].get(outcome, 0)
        table = table[
            dataset.eq(choice)
            & table.age_grp.map(lambda a: age_limits(a)[1] >= minimum)
        ]
        age = st.selectbox("Age group", sorted(table.age_grp.unique(), key=age_limits))
        sex = st.selectbox("Sex", [s for s in SEXES if s in set(table.sex_grp)])
        race = st.selectbox(
            "Race/ethnicity", [r for r in RACES if r in set(table.race_grp)]
        )
        show = st.radio(
            "Show", ["Rate", "Lower 95% CI", "Upper 95% CI", "Relative CI width"]
        )
        quintiles = st.radio(
            "Color scale", ["Quintiles", "Continuous"], horizontal=True
        )
    table = table[
        table.age_grp.eq(age) & table.sex_grp.eq(sex) & table.race_grp.eq(race)
    ].copy()
    if table.empty:
        main.info("No rates for this selection.")
        return
    prevalence = table.mx_name.iloc[0] == "prevalence"
    unit = "%" if prevalence else table.mx_name.iloc[0].replace("per", "per 100,000", 1)
    values = ["mx", "mx_lower", "mx_upper"]
    table[values] *= 100 if prevalence else 1e5
    table["width"] = (table.mx_upper - table.mx_lower) / table.mx
    column = dict(zip(["Rate", "Lower 95% CI", "Upper 95% CI", "Relative CI width"],
                      [*values, "width"], strict=True))[show]  # fmt: skip
    level = table.geolevl.iloc[0]
    with side:
        st.caption(
            f"{table.mx.notna().sum()} areas with a rate. Median {short(table.mx.median())} {unit}. "
            f"Imputed {table.q_flag.eq(1).sum()}, unstable {table.q_flag.eq(2).sum()}."
            + (f" Ages {minimum} and over only." if minimum else "")
        )
        st.download_button(
            "Download selection", table.to_csv(index=False), "baseline.csv"
        )
    with main:
        map_view, table_view = st.tabs(["Map", "Table"])
        with map_view:
            joined = shapes(level).merge(table, on="geoid", how="left")
            paint, legend = rate_colors(joined[column], quintiles == "Quintiles")
            text = joined[["geoid", "geometry"]].assign(
                name=joined.lctn_nm.fillna(joined.place),
                quality=joined.q_flag.map(QUALITY).fillna("No estimate"),
                imputed=joined.impute_src.fillna(""),
                **{v: number(joined[v]) for v in values},
            )
            title = show if column == "width" else f"{show}, {unit}"
            draw(text, level, paint, legend, title,
                 f"<b>{{name}}</b> ({{geoid}})<br>{{mx}} {unit}<br>95% CI {{mx_lower}} to "
                 "{mx_upper}<br>{quality} {imputed}")  # fmt: skip
        table_view.dataframe(
            table[["geoid", "lctn_nm", *values, "q_flag", "impute_src"]],
            hide_index=True,
        )


def results_tab() -> None:
    runs = sorted(
        Path("results").glob("*/hia_*"), key=lambda p: p.name[-15:], reverse=True
    )
    if not runs:
        st.info("No results found. Run 'sphere hia <project>' first.")
        return
    side, main = st.columns([1, 3])
    with side:
        project = st.selectbox(
            "Project", list(dict.fromkeys(p.parent.name for p in runs))
        )
        runs = [p for p in runs if p.parent.name == project]
        run = st.selectbox(
            "Run", runs, format_func=lambda p: p.name.removeprefix("hia_")
        )
        config = Path(f"config/projects/{project}.yaml")
        labels = yaml.safe_load(config.read_text("utf-8")) if config.exists() else {}
        scenarios = {
            "counterfactual": "Counterfactual",
            **labels.get("scenario_labels", {}),
        }
        burden = st.radio(
            "Analysis", ["Attributable burden", "Difference between scenarios"]
        )
        burden = burden == "Attributable burden"
        pairs = {p: p.name.split("_vs_", 1) for p in sorted(run.glob("*_vs_*"))}
        pairs = {p: v for p, v in pairs.items() if (v[0] == "counterfactual") == burden}
        if not pairs:
            main.info("This run has no comparison of this kind.")
            return

        def describe(path):
            reference, test = (scenarios.get(name, name) for name in pairs[path])
            return test if burden else f"{test} vs {reference}"

        comparison = st.selectbox("Scenario", list(pairs), format_func=describe)
        sources = labels.get("source_labels", {})
        folder = st.selectbox("Exposure source", sorted(comparison.iterdir()),
                              format_func=lambda p: sources.get(p.name, p.name))  # fmt: skip
        analysis_geo = run.name.removeprefix("hia_")[:-16]
        levels = {analysis_geo: "by_geo", "tract": "by_tract", "county": "by_county"}
        levels[analysis_geo] = "by_geo"
        levels = {k: v for k, v in levels.items() if (folder / f"{v}.csv").exists()}
        level = st.selectbox(
            "Geography", list(levels), format_func=lambda v: v.replace("_", " ")
        )
        table = load(folder / f"{levels[level]}.csv")
        outcomes = table.drop_duplicates("run_id").set_index("run_id").otcm_nm
        outcome = st.selectbox("Health outcome", list(outcomes.index),
                               format_func=lambda r: f"{r} · {outcomes[r]}")  # fmt: skip
        table = table[table.run_id.eq(outcome)]
        pollutants = sorted(table.pollutant.unique(), key=["PM25", "NO2", "BC"].index)
        pollutant = st.selectbox("Pollutant", pollutants)
        noun = "deaths" if "mortality" in outcomes[outcome] else "cases"
        metrics = {"rate_per_100k": f"Attributable {noun} per 100,000 residents",
                   "y_central": f"Attributable {noun}"}  # fmt: skip
        if burden:
            metrics["pct_of_cases"] = f"% of all {noun}"
        else:
            metrics = {k: "Change in " + v.lower() for k, v in metrics.items()}
            metrics["pct_change_attrib"] = f"% change in attributable {noun}"
            metrics["prob_decrease"] = "Probability of a decrease"
        metric = st.radio("Show", list(metrics), format_func=metrics.get)
        with st.expander("Color scale"):
            root = st.radio("Scale", ["Square root", "Linear"]) == "Square root"
            cap = st.slider("Ends at this percentile", 90.0, 100.0, 99.0, 0.5) / 100
            fewest = st.number_input(
                "Gray out areas with fewer residents than", 0, step=5
            )
    selected = table[table.pollutant.eq(pollutant)].copy()
    selected["geoid"] = selected["geoid" if level == analysis_geo else level]
    totals = load(folder / "totals.csv")
    total = totals[totals.run_id.eq(outcome) & totals.pollutant.eq(pollutant)].iloc[0]
    with side:
        sign = "" if burden else "+"
        st.markdown(
            f"**{'Total' if burden else 'Change'}: {short(total.y_central, sign)} {noun}** "
            f"(95% UI {short(total.y_lower, sign)} to {short(total.y_upper, sign)})"
        )
        st.download_button(
            "Download selection", selected.to_csv(index=False), "results.csv"
        )
    with main:
        map_view, table_view = st.tabs(["Map", "Table"])
        with map_view:
            # Blocks without residents are left out to keep the map fast.
            joined = shapes(level).merge(
                selected, on="geoid", how="inner" if level == "block" else "left"
            )
            values = joined[metric].where(joined.P.ge(fewest))
            kind = "sequential" if burden else "diverging"
            kind = "probability" if metric == "prob_decrease" else kind
            paint, legend = color_scale(values, kind, root, cap)
            shown = ["P", "y_central", "y_lower", "y_upper", "rate_per_100k"]
            text = joined[["geoid", "place", "geometry"]].assign(
                ages=joined.geoid.map(
                    residents_by_age(folder, level, outcome, pollutant)
                ).fillna(""),
                **{v: number(joined[v]) for v in shown},
            )
            draw(text, level, paint, legend, metrics[metric],
                 f"<b>{{place}}</b> ({{geoid}})<br>{{y_central}} {noun} (95% UI {{y_lower}} to "
                 "{y_upper})<br>{rate_per_100k} per 100,000<br>{P} residents analyzed<br>"
                 "<small>{ages}</small>")  # fmt: skip
            if not burden:
                st.caption(
                    f"Blue means fewer {noun} under {describe(comparison)}, red means more."
                )
        columns = ["geoid", "P", "y_central", "y_lower", "y_upper", *metrics]
        table_view.dataframe(selected[list(dict.fromkeys(columns))], hide_index=True)


def residents_by_age(
    folder: Path, level: str, outcome: str, pollutant: str
) -> dict[str, str]:
    """Analyzed residents by age for the tooltip. Block runs don't have this file."""
    path = folder / "cells_long.csv"
    if not path.exists():
        return {}
    cells = load(path)
    cells = cells[cells.run_id.eq(outcome) & cells.pollutant.eq(pollutant)]
    people = cells.groupby([cells.geoid.str[: GEOID_LENGTH[level]], "age_grp"]).P.sum()
    people = people.reset_index().sort_values(
        "age_grp", key=lambda s: s.map(age_limits)
    )
    people["text"] = (
        people.age_grp.str.replace("<", "&lt;") + ": " + people.P.map("{:,.0f}".format)
    )
    return people.groupby("geoid").text.agg("<br>".join).to_dict()


def main() -> None:
    st.set_page_config("SPHERE", layout="wide")
    st.title("SPHERE")
    page = st.segmented_control(
        "Page", ["Baseline health", "Results"], default="Baseline health",
        label_visibility="collapsed",
    )  # fmt: skip
    if page == "Results":
        results_tab()
    else:
        baseline_tab()


if __name__ == "__main__":
    main()
