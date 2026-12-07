# BREATHE HIA explorer (Shiny)

An interactive app for the pipeline's inputs and results. It reads `config.R`
and `R/geo.R` from the repo, so it always uses the same paths, labels and map
layers as the scripts. It commits no data.

## Run

From the repo root (the folder with `config.R`):

```r
shiny::runApp("app")
```

From elsewhere, point it at the repo first:
`Sys.setenv(BREATHE_ROOT = "path/to/breathe-hia")`.

**Packages:** shiny, bslib, leaflet, sf, dplyr, readr, DT, htmltools.

**Needs:**
- `baseline_outcomes_file` (from `combine_baseline_outcomes.R`)
- the `*_map` layers in the boundary GeoPackage (from `prepare_sfba_blocks.R`
  with `make_map_layers <- TRUE`; or `geo_source <- "tigris"`)
- for the Results map: `hia_person.R` outputs in
  `results/<project>/hia_<geo>_<timestamp>/` (or `results_dir` in `config.R`)

## Tabs

| Tab | File | Shows |
|---|---|---|
| Health outcomes at baseline | `R/mod_baseline.R` | One baseline stratum: outcome × source/geography/year × age × sex × race |
| Results map | `R/mod_results.R` | Attributable burden, or the change between two scenarios, by area |
| Burden charts *(planned)* | `R/mod_burden.R` | Bar charts of attributable burden by outcome and scenario, with UIs |

**Health outcomes at baseline**
- Rates are shown per 100,000 person-years; prevalence is shown as %.
- State-level rates (e.g. GBD asthma incidence) are drawn over the whole SFBA.
- The popup gives the CI, quality flag and, where present, `imputed_from`.
- Age groups are those the HIA uses: bands entirely below an outcome's
  minimum age (`outcome_min_age` in `config.R`, e.g. 15+ for the mortality
  outcomes with adult relative risks) are not offered.

**Results map**
- **Attributable burden:** a comparison from `counterfactual`. The map shows
  cases attributable to the scenario's concentrations, from white to dark red.
- **Difference between scenarios:** any other comparison. The map shows the
  change test − reference: blue for fewer cases, white for no change, red for
  more. The scale is symmetric about 0.
- **Choices:**
  - Project (folders under `results/`), then that project's HIA runs (newest
    first), scenario, exposure source, health outcome run, pollutant.
  - Geography: the run's analysis geography (`by_geo`), plus tracts
    (`by_tract`) and counties (`by_county`) when those files exist.
- **Metrics:**
  - rate per 100,000 analysed residents
  - cases
  - % of all cases (burden) or % change in the reference burden (difference)
  - probability of a decrease (difference)
- **Values:** Monte Carlo medians, as in `hia_person.R`. The sidebar total
  comes from `totals.csv`, with exact 95% UIs.
- **Colour scale:** as in `map_burden_person.R` / `map_impact_person.R`.
  - Signed square-root by default (or linear).
  - Capped at the 99th percentile of |value|; units beyond the cap are drawn
    at the end of the scale and counted in the sidebar.
  - Units with no analysed residents, or fewer than a threshold you set, are
    grey.
  - At block level, units with no residents are not drawn.

**Popups (Results map)** show the analysed residents of the unit, with a
breakdown by age group. The breakdown is summed from `cells_long.csv`, which
`hia_person.R` writes for tract and block-group runs, so it reflects each
run's age limits (e.g. `outcome_min_age`) and age groups. Block runs have no
`cells_long.csv`, so their popups show the total only.

## Map shapes

Counties, tracts and block groups are the exact TIGER/Line polygons
(`load_sfba_geo(..., map = FALSE)`) clipped to a land outline: the
water-erased `counties_map` layer with channels narrower than about 200 m
filled in. The bay, estuary and harbours stay cut out. Creeks and ponds along
unit boundaries don't leave gaps, which they do in the `*_map` layers.
Blocks use `blocks_map` as is.

Building the shapes takes a little while the first time, so they're cached in
`data/processed/app_cache/` (not in git). They're rebuilt automatically when
the boundary GeoPackage changes. Delete the folder to force a rebuild.

## Wording

Labels come from the pipeline's config files, so maps and plots made by
scripts can use the same wording:

| Names | Set in | Setting |
|---|---|---|
| Scenarios (`BF-1EP` → "2050 baseline") | `config/projects/<project>.R` | `scenario_labels` |
| Exposure sources (`PortRelated` → "Port") | `config/projects/<project>.R` | `source_labels` |
| Pollutants (`PM25` → "PM2.5") | `config.R` | `pollutant_labels` |
| Health outcomes | `config.R` | `outcome_labels` |

The project is the one the selected HIA run belongs to. The app reads the
project file each time a run is selected (or "Rescan results" is pressed), so
edits show without a restart. `R/labels.R` holds fallbacks only (e.g.
`counterfactual` → "Counterfactual"). Names labelled nowhere are shown as they
are.

## Layout

```
app/
├── app.R               # page layout; one nav_panel + one server call per tab
└── R/                  # sourced automatically by Shiny, alphabetically
    ├── labels.R        # wording for scenarios, sources, pollutants, outcomes
    ├── map_helpers.R   # base map, colour scales, draw_choropleth()
    ├── mod_baseline.R  # Health outcomes at baseline tab
    ├── mod_results.R   # Results map tab
    ├── results_data.R  # find and read hia_person.R outputs
    └── setup.R         # find repo, source config.R, data, map layers
```

**To add a tab:**
1. Write `R/mod_<name>.R` with `<name>_ui(id)` and `<name>_server(id, ...)`.
2. Add one `nav_panel()` and one server call in `app.R`.

A map tab builds an sf with `geoid`, `value`, `label` and `popup`, then calls
`draw_choropleth()` with either a leaflet palette or a `result_scale()`.
