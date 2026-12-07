# BREATHE HIA pipeline

Person-level health impact assessment of traffic-related air pollution (PM2.5,
NO2, BC) in the San Francisco Bay Area. The pipeline is scenario-agnostic: a
project's scenarios and pollutant sources are taken from its exposure folder
and file names, and project-specific settings are in its project config
(`config/projects/<project>.R`).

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
│   ├── geo.R                   # census geography, California county centroids / neighbours
│   └── outcomes.R              # check_outcome(), impute_nearest(), ci_from_se()
├── app/                        # Shiny app: shiny::runApp("app") (see app/README.md)
├── scripts/
│   ├── 00_geography/           # prepare_sfba_blocks.R (boundary GeoPackage, run once)
│   ├── 01_population/          # prepare_pop_0_17_SEER.R (ALRI denominator)
│   ├── 02_baseline_outcomes/   # 8 cleaning scripts + combine_baseline_outcomes.R
│   ├── 03_exposure/            # prepare_exposure_population.R
│   ├── 04_hia/                 # hia_person.R (baseline burden + scenario impact)
│   └── tools/                  # compare_hia_runs.R (sensitivity: compare two result sets),
│                               # check_chis_imputation.R, check_ihd_imputation.R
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
| 2 | `scripts/02_baseline_outcomes/clean_*.R` (any order, after step 1) | one file for each outcome in `data/processed/` (below) |
| 3 | `scripts/02_baseline_outcomes/combine_baseline_outcomes.R` | `data/processed/all_baseline_outcomes.csv` |
| 4 | `Rscript scripts/03_exposure/prepare_exposure_population.R port_elec` | `data/processed/port_elec/prep_<timestamp>/` |
| 5 | `Rscript scripts/04_hia/hia_person.R port_elec [prep folder]` | `results/port_elec/hia_<geo>_<timestamp>/` |

Steps 0–3 are shared by all projects; steps 4–5 are run per project. The first
time the IHD or CHIS script needs California county centroids (nearest-county
imputation), they are built from the California tract file downloaded in step
0 and saved as `data/raw/census_boundaries/ca_county_centroids_2019.csv`.

### Baseline outcome cleaning scripts (step 2)

| Script | Outcome | Geography | Writes (`data/processed/`) |
|---|---|---|---|
| `clean_ac_mortality_tract_USALEEP.R` | All-cause mortality | tract | `ac_mortality_ct_tract_2020_USALEEP.csv` |
| `clean_ac_mortality_county_IHME.R` | All-cause mortality | county | `ac_mortality_county_2019_IHME.csv` |
| `clean_lcan_mortality_county_IHME.R` | Lung cancer mortality | county + state | `lcan_mortality_county_2019_IHME.csv` |
| `clean_ihd_mortality_CDC.R` | Ischemic heart disease mortality | county + state | `ihd_mortality_county_state_2019_CDC.csv` |
| `clean_asthma_prevalence_CHIS.R` | Current asthma prevalence, children and adults | county + state | `child_current_asthma_state_county_2021_2022_CHIS.csv`, `adult_current_asthma_state_county_2021_2022_CHIS.csv` |
| `clean_adult_asthma_prevalence_CDCPlaces.R` | Current asthma prevalence, adults | tract + county | `adult_current_asthma_ctract_county_2019_CDCPlaces.csv` |
| `clean_alri_county_HCAI.R` | Acute lower respiratory infection, children | county | `alri_county_2019_HCAI.csv` |
| `clean_asthma_incidence_GBD.R` | Asthma incidence, children and adults | state | `asthma_incidence_2019_IHMEGBD.csv` |

Each script checks its output with `check_outcome()` (`R/outcomes.R`) before
writing; `combine_baseline_outcomes.R` checks every file again and the
combined data.

## Interactive app

`app/` is a Shiny app for exploring the inputs and results:

- **Health outcomes at baseline:** map and table of the combined baseline health outcome
  rates (step 3), by outcome, source, age, sex and race.
- **Results map:** attributable burden, or the change between two scenarios,
  from `hia_person.R` (step 5), for any project, comparison, source, outcome
  run and pollutant.

From the repo root:

```r
shiny::runApp("app")
```

Scenario and source names are shown with the `scenario_labels` and
`source_labels` of each project file; pollutant and outcome names with
`pollutant_labels` and `outcome_labels` in `config.R`. See
[`app/README.md`](app/README.md) for the tabs, settings and how to add one.

## Raw inputs

Not in git. Place these in `data/raw/` (names as set at the top of each script):

**Baseline health outcomes** (`data/raw/baseline_health_outcomes/`)
- `BenMAP_Ready_USALEEP_AllCauseRates_2020.csv` — USALEEP all-cause, tract
- `IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV` — IHME all-cause, county
- `IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_{BOTH,FEMALE,MALE}_Y2025M06D15.csv` — IHME lung cancer
- CDC WONDER IHD exports (Underlying Cause of Death 1999–2020, 2019, ICD-10
  I20–I25, Ten-Year Age Groups, Show Suppressed and Show Zero Values on).
  County files must cover **all California counties** (States: California, no
  county selection), so suppressed counties can be imputed from their nearest
  neighbours; the script stops otherwise.

  | File | Group By ("Age" = Ten-Year Age Groups) |
  |---|---|
  | `ihd_mortality_state_2019_CDC_age.csv` | State; Age |
  | `ihd_mortality_state_2019_CDC_age_sex.csv` | State; Age; Sex |
  | `ihd_mortality_state_2019_CDC_age_hisp.csv` | State; Age; Hispanic Origin |
  | `ihd_mortality_state_2019_CDC_age_sex_hisp.csv` | State; Age; Sex; Hispanic Origin |
  | `ihd_mortality_state_2019_CDC_age_race_hisp.csv` | State; Age; Race; Hispanic Origin |
  | `ihd_mortality_state_2019_CDC_age_sex_race.csv` | State; Age; Sex; Race; Hispanic Origin |
  | `ihd_mortality_county_2019_CDC_age.csv` | County; Age |
  | `ihd_mortality_county_2019_CDC_age_sex.csv` | County; Age; Sex |
  | `ihd_mortality_county_2019_CDC_age_hisp.csv` | County; Age; Hispanic Origin |
  | `ihd_mortality_county_2019_CDC_age_sex_hisp.csv` | County; Age; Sex; Hispanic Origin |
  | `ihd_mortality_county_2019_CDC_age_sex_race_hisp.csv` | County; Age; Sex; Race; Hispanic Origin, plus the both-sexes rows (County; Age; Race; Hispanic Origin) |

  Files without Sex give both-sexes rates. The county race file was too large
  to export in one piece: it was exported for Female, Male and both sexes
  separately and the three combined into one file. A separate county
  `..._age_race_hisp.csv` is not used, since its rows are already in that file
  (listing both stops the script with a duplicate-strata error). The files are
  listed, with the race groups each supplies, in `files` at the top of
  `clean_ihd_mortality_CDC.R`.

- `ALRI_2019_CS3044.csv` — HCAI custom request CS3044 (restricted)
- `IHME_GBD_2019_asthma.csv` — GBD asthma incidence (Incidence, Rate, California)
- CHIS current asthma prevalence (CA Health and Human Services Open Data
  Portal): file name set as `chis_raw_file` in the CHIS script. If missing,
  the script downloads it once (CKAN API) and saves it there.
- CDC PLACES 2021 release, current asthma (adults): tract file in the "GIS
  Friendly Format" and county file "Local Data for Better Health"; file names
  set as `places_raw_files` in the PLACES script. If missing, the script
  downloads them once (Socrata API) and saves them there.

**Population** (`data/raw/population_data/`, `data/raw/simulated_population/`)
- `ca.1990_2024.singleages.through89.90plus.txt` — SEER county population, single ages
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
   its scenarios, comparisons, sources and labels (`scenario_labels`,
   `source_labels`, used by the app and in plots).
3. Run steps 4 and 5 with `<project>` as the argument.

## Conventions

- **Geography:** 2010-census definitions throughout (TIGER/Line 2019). Persons
  are assigned to land blocks; block groups and tracts are GEOID prefixes.
  Baseline rates keep their own geography (tract, county or state) and are
  attached by GEOID prefix. Tract-level rates may include water-only tracts
  (codes 99xxxx); no one lives there, so they are never used.
- **Units:** baseline rates are per person (or per person-year); `mx_name` is
  one of `mx_names` in `config.R` ("deaths per person-year", "cases per
  person-year", "prevalence"). Aggregate age rows ("All ages",
  "Age-standardized") are removed in the cleaning scripts.
- **Race/ethnicity:** IHME categories, labels in `race_labels` (`config.R`):
  Hispanic (any race) plus non-Hispanic White, Black, American Indian /
  Alaskan Native and Asian / Pacific Islander. Persons with no matching
  category ("Other") get the Total rate in race-stratified runs.
- **`q_flag`:** 0 reliable, 1 imputed (suppressed in the source), 2 unstable,
  3 no estimate. Each run in `hia_person.R` lists the `q_flag` values it uses.

## Suppressed rates

| Source | Suppression | Imputed value | Uncertainty |
|---|---|---|---|
| CDC WONDER IHD | counts of 1–9 | pooled rate (total deaths / total population) of the 3 nearest California counties by centroid distance, same age × sex × race × Hispanic origin; else the California rate; else (and for suppressed state cells) the 1–9 midpoint; count limited to 1–9 | Poisson SE of the pooled rate (uniform 1–9 for the midpoint) |
| CHIS asthma prevalence | relative SE ≥ 0.5 | mean of the 3 nearest counties' published estimates, same age group; else the California estimate | relative SE 0.5 (the suppression threshold) |
| HCAI ALRI | counts of 1–10 ("<11") | Poisson(5.5) truncated to 1–10: mean 5.36 | variance 4.49, summed with observed counts' Poisson variance |
| IHME (all-cause, lung cancer) | small groups left blank | none: `q_flag` 3 (race-stratified runs fall back to the Total rate) | — |

The number of neighbours is `impute_k_neighbours` in `config.R`. Confidence
intervals for imputed values are built on the log scale, matching the
lognormal rate draws in `hia_person.R`.
