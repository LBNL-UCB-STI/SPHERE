# BREATHE HIA pipeline

Person-level health impact assessment of traffic-related air pollution (PM2.5,
NO2, BC) in the San Francisco Bay Area. Scenario-agnostic: a project's
scenarios and pollutant sources are taken from its exposure folder and file
names, so new projects (e.g. commodity flows) need a project config, not code
changes.

All scripts are run from the repository root (open `breathe-hia.Rproj`, or
`cd` to this folder before `Rscript`). Every script starts with
`source("config.R")`.

## Repository layout

```
breathe-hia/
├── config.R                    # all settings (study area, geography, labels, paths)
├── config/projects/
│   └── port_elec.R             # one file per project: scenarios, comparisons, sources
├── R/                          # functions only, sourced by config.R
│   ├── geo.R                   # census geography, county centroids / neighbours
│   └── outcomes.R              # check_outcome(), impute_nearest()
├── scripts/
│   ├── 00_geography/           # prepare_sfba_blocks.R (boundary GeoPackage, run once)
│   ├── 01_population/          # SEER 0-17 population (ALRI denominator)
│   ├── 02_baseline_outcomes/   # 7 cleaning scripts + combine_baseline_outcomes.R
│   ├── 03_exposure/            # prepare_exposure_population.R
│   ├── 04_hia/                 # hia_person.R (baseline burden + scenario impact)
│   └── tools/                  # compare_by_geo.R (new vs old outputs)
├── data/                       # NOT in git (see .gitignore); folders kept with .gitkeep
│   ├── raw/
│   │   ├── baseline_health_outcomes/
│   │   ├── census_boundaries/tiger_line_shapefiles/2019/
│   │   ├── exposure_data/<project>/<scenario>/*_concentrations.parquet
│   │   ├── population_data/
│   │   └── simulated_population/
│   └── processed/
└── results/                    # NOT in git
```

## Run order

| Step | Script | Writes |
|---|---|---|
| 0 | `scripts/00_geography/prepare_sfba_blocks.R` (once) | `tl_2019_06_sfbablock10.gpkg` |
| 1 | `scripts/01_population/prepare_pop_0_17_SEER.R` | `data/raw/population_data/pop_0_17_sex_race_county_2019.csv` |
| 2 | `scripts/02_baseline_outcomes/clean_*.R` (any order) | one file each in `data/processed/` |
| 3 | `scripts/02_baseline_outcomes/combine_baseline_outcomes.R` | `data/processed/all_baseline_outcomes.csv` |
| 4 | `Rscript scripts/03_exposure/prepare_exposure_population.R port_elec` | `data/processed/port_elec/prep_<timestamp>/` |
| 5 | `Rscript scripts/04_hia/hia_person.R port_elec [prep folder]` | `results/port_elec/hia_<geo>_<timestamp>/` |

Steps 1–3 are shared by all projects; steps 4–5 are run per project. Step 1
must come before the ALRI cleaning script. The first time the IHD or CHIS
script needs California county centroids (nearest-county imputation), they are
built from the California tract file downloaded in step 0 and saved as
`data/raw/census_boundaries/ca_county_centroids_2019.csv`.

## Raw inputs

Not in git. Place these in `data/raw/` (names as expected by the scripts):

**Baseline health outcomes** (`data/raw/baseline_health_outcomes/`)
- `BenMAP_Ready_USALEEP_AllCauseRates_2020.csv` — USALEEP all-cause, tract
- `IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV` — IHME all-cause, county
- `IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_{BOTH,FEMALE,MALE}_Y2025M06D15.csv` — IHME lung cancer
- CDC WONDER IHD exports (all California counties):
  `ihd_mortality_state_2019_CDC_{age,age_sex,age_sex_race,age_sex_hisp}.csv`,
  `ihd_mortality_county_2019_CDC_{age,age_sex,age_sex_race,age_sex_hisp}.csv`
- `ALRI_2019_CS3044.csv` — HCAI custom request (restricted)
- `IHME_GBD_2019_asthma.csv` — GBD asthma incidence
- CHIS current asthma prevalence is downloaded by its script (CKAN API).

**Population** (`data/raw/population_data/`, `data/raw/simulated_population/`)
- `ca.1990_2024.singleages.through89.90plus.txt` — SEER county population
- `sfbay-tr_capacity_1_5-20230608_activitysim_data_persons.csv` — ActivitySim persons

**Exposure** (`data/raw/exposure_data/port_elec/<scenario>/`)
- IMPACTS `<source>_concentrations.parquet` files, one folder per scenario
  (`baseline`, `BF-06EP`, ...)

**Census boundaries** (`data/raw/census_boundaries/tiger_line_shapefiles/2019/`)
- Nothing to add by hand. `prepare_sfba_blocks.R` downloads the TIGER/Line 2019
  California block, block-group and tract files (once; the zips are kept in
  this folder; counties are built from tracts) and writes `tl_2019_06_sfbablock10.gpkg`
  with the layers `blocks`, `block_groups`, `tracts`, `counties` and their
  water-erased `*_map` versions. Alternatively set `geo_source <- "tigris"` in
  `config.R` to skip this script and download boundaries on first use.

## Adding a project

1. Put its exposure files in `data/raw/exposure_data/<project>/<scenario>/`.
2. Copy `config/projects/port_elec.R` to `config/projects/<project>.R` and set
   its scenarios, comparisons and sources.
3. Run steps 4 and 5 with `<project>` as the argument.

## Conventions

- Geography: 2010-census definitions throughout (TIGER/Line 2019). Persons are
  assigned to blocks; block groups and tracts are GEOID prefixes.
- Baseline rates: per person (or per person-year); `mx_name` is one of
  `mx_names` in `config.R`. `check_outcome()` enforces this.
- Race/ethnicity: IHME categories, labels in `race_labels` (`config.R`);
  Hispanic (any race) plus non-Hispanic White, Black, AIAN, Asian / Pacific
  Islander.
- `q_flag`: 0 reliable, 1 imputed, 2 unstable, 3 no estimate.
