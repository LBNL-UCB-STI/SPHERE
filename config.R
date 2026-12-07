# config.R
# Central configuration file for the BREATHE HIA pipeline.
# Every script starts with source("config.R"); run scripts from the repository
# root (the folder that contains this file), e.g.
#   Rscript scripts/04_hia/hia_person.R port_elec
#
# Settings only. Functions live in R/ and are sourced at the end of this file:
#   R/geo.R       census geography (blocks, tracts, counties, neighbours)
#   R/outcomes.R  checks and imputation for cleaned baseline outcome files

# -----------------------------------------------------------------------------
# Study area
# -----------------------------------------------------------------------------
# San Francisco Bay Area county FIPS codes (9 counties)
sfba_fips <- c("06001", "06013", "06041", "06055", "06075",
               "06081", "06085", "06095", "06097")

# County-only FIPS (3-digit, for tract-level filtering)
sfba_fips_3 <- c("001", "013", "041", "055", "075",
                 "081", "085", "095", "097")

# County names (for datasets that use names instead of FIPS)
sfba_names <- c("Alameda", "Contra Costa", "Marin", "Napa",
                "San Francisco", "San Mateo", "Santa Clara",
                "Solano", "Sonoma")

# Named vector linking FIPS to names (useful for joins and labels)
sfba_lookup <- setNames(sfba_names, sfba_fips)

# State FIPS
ca_fips <- "06"

# All 58 California counties (FIPS -> name). Used for nearest-county imputation
# (neighbours outside the SFBA) and to match datasets that give county names.
ca_county_names <- setNames(
  c("Alameda", "Alpine", "Amador", "Butte", "Calaveras", "Colusa", "Contra Costa",
    "Del Norte", "El Dorado", "Fresno", "Glenn", "Humboldt", "Imperial", "Inyo",
    "Kern", "Kings", "Lake", "Lassen", "Los Angeles", "Madera", "Marin", "Mariposa",
    "Mendocino", "Merced", "Modoc", "Mono", "Monterey", "Napa", "Nevada", "Orange",
    "Placer", "Plumas", "Riverside", "Sacramento", "San Benito", "San Bernardino",
    "San Diego", "San Francisco", "San Joaquin", "San Luis Obispo", "San Mateo",
    "Santa Barbara", "Santa Clara", "Santa Cruz", "Shasta", "Sierra", "Siskiyou",
    "Solano", "Sonoma", "Stanislaus", "Sutter", "Tehama", "Trinity", "Tulare",
    "Tuolumne", "Ventura", "Yolo", "Yuba"),
  paste0(ca_fips, sprintf("%03d", seq(1, 115, by = 2))))
stopifnot("sfba_lookup must agree with ca_county_names" =
            identical(unname(ca_county_names[sfba_fips]), sfba_names))

# -----------------------------------------------------------------------------
# Analysis geography
# -----------------------------------------------------------------------------
# "block" (default), "block_group" or "tract". The smallest geography results
# are built on. Persons are always assigned to BLOCKS in the prep; block groups
# and tracts are the first 12 / 11 characters of the block GEOID. Baseline
# outcome rates keep their own geography (tract / county / state).
analysis_geo <- "tract"
stopifnot(analysis_geo %in% c("tract", "block", "block_group"))

# GEOID lengths (state 06 | county 06001 | tract 06001400100 |
# block group 060014001001 | block 060014001001000)
geoid_nchar      <- c(state = 2L, county = 5L, tract = 11L, block_group = 12L, block = 15L)
analysis_geo_len <- geoid_nchar[[analysis_geo]]

# -----------------------------------------------------------------------------
# Census boundaries: vintage and source
# -----------------------------------------------------------------------------
# All geographies are 2010-census definitions (2010 blocks, block groups and
# tracts). TIGER/Line releases 2011-2019 use these; 2020 and later use 2020
# definitions, which do NOT match the 2010 block GEOIDs in the prep output.
tiger_year <- 2019L
stopifnot("tiger_year must be 2011-2019 (2010-census geographies)" = tiger_year %in% 2011:2019)

# "local":  read the GeoPackage written once by prepare_sfba_blocks.R
#           (analysis layers + water-erased map layers). Default: a fixed
#           snapshot, works offline.
# "tigris": download from the Census Bureau with the tigris package (no API key;
#           cached after the first download); map layers are water-erased on
#           the fly (slow for blocks).
# Both give the same 2010-vintage TIGER/Line geography.
geo_source <- "local"
stopifnot(geo_source %in% c("tigris", "local"))

sfba_blocks_file <- sprintf(
  "data/raw/census_boundaries/tiger_line_shapefiles/%d/tl_%d_06_sfbablock10.gpkg",
  tiger_year, tiger_year)

# California county centroids (all 58), for nearest-county imputation.
# Built once from the TIGER/Line California tract file by
# load_ca_county_centroids() (R/geo.R).
ca_county_centroid_file <- sprintf("data/raw/census_boundaries/ca_county_centroids_%d.csv", tiger_year)

# Old scripts only (see load_legacy_tracts() in R/geo.R)
legacy_tract_file <- "data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_06_sfbatract_cleaned.shp"

# -----------------------------------------------------------------------------
# Shared inputs (the same for every project)
# -----------------------------------------------------------------------------
population_file <- "data/raw/simulated_population/sfbay-tr_capacity_1_5-20230608_activitysim_data_persons.csv"
pop_crs         <- 4269    # home_x / home_y (NAD83 lon/lat)

# Combined baseline outcomes: written by combine_baseline_outcomes.R, read by hia_person.R
baseline_outcomes_file <- "data/processed/all_baseline_outcomes.csv"

# Minimum age for outcomes whose relative risks come from adult studies.
# Used by hia_person.R (persons below it are excluded from the run) and by
# the app (age groups below it are not offered). Though the RR's are
# based on ages 18+, the baseline health outcomes are only available in 5 year age groups
# for the mortality outcomes (e.g. 15-19) We include only 18+ in the analysis, but
# apply the 15-19 age group baseline rate to 18 and 19 year-olds,
outcome_min_age <- c(
  "All-cause mortality"              = 18L,
  "Ischemic heart disease mortality" = 18L,
  "Lung cancer mortality"            = 18L
)

# -----------------------------------------------------------------------------
# Baseline health outcomes: race/ethnicity, sex, units, imputation
# -----------------------------------------------------------------------------
# IHME categories: Hispanic (any race) is its own group; the others are
# non-Hispanic single race. The VALUES are what race_grp (outcome data) and
# race (population) contain; the names are handles for scripts, e.g.
# race_labels[["Asian"]]. Change a label here and nowhere else.
race_labels <- c(
  Total    = "Total",
  Hispanic = "Hispanic",
  White    = "White",
  Black    = "Black",
  AIAN     = "American Indian / Alaskan Native",
  Asian    = "Asian / Pacific Islander"
)
race_grps <- unname(race_labels)    # allowed race_grp values
sex_codes <- c("Both", "Male", "Female")

# IHME files: race_name / sex_name -> race_grp / sex_grp. IHME calls the
# Hispanic group "Latino" and spells Asian / Pacific Islander "API" (all-cause
# file) or "Asian" (lung cancer file).
ihme_race_map <- c(
  Total  = race_labels[["Total"]],
  Latino = race_labels[["Hispanic"]],
  White  = race_labels[["White"]],
  Black  = race_labels[["Black"]],
  AIAN   = race_labels[["AIAN"]],
  API    = race_labels[["Asian"]],
  Asian  = race_labels[["Asian"]]
)
ihme_sex_map        <- c(Both = "Both", Male = "Male", Female = "Female")
ihme_aggregate_ages <- c("All Ages", "Age-standardized")

# Columns every cleaned outcome file has, and the allowed units of mx (per person)
outcome_cols <- c("geoid", "geolevl", "lctn_nm", "age_grp", "sex_grp", "race_grp",
                  "otcm_nm", "year", "source", "mx_name", "mx", "mx_lower", "mx_upper", "q_flag")
mx_names     <- c("deaths per person-year", "cases per person-year", "prevalence")

# Imputation of suppressed county rates (IHD, CHIS): the k nearest California
# counties by centroid distance (impute_nearest() in R/outcomes.R).
impute_k_neighbours <- 3

# -----------------------------------------------------------------------------
# Projects: one config file per project in config/projects/{project}.R
# -----------------------------------------------------------------------------
project_config_dir <- "config/projects"

project_defaults <- list(
  scenarios        = NULL,                # NULL = every scenario folder
  scenario_exclude = "^[._]|^archive$",   # folders skipped when scenarios = NULL
  grid_scenario    = "baseline",          # scenario whose grid locates people
  comparisons      = NULL,                # data.frame(reference, test); reference "counterfactual" = burden
  hia_sources      = NULL,                # pollutant sources to analyse; NULL = every source in the manifest
  grid_crs         = 26910,               # IMPACTS grid (UTM 10N)
  pollutant_cols   = c(PM25 = "TotalPM25", NO2 = "NO2", BC = "BC"),  # output = input column
  source_labels    = character(0),        # plot labels; file stems are used otherwise
  scenario_labels  = character(0)         # plot labels; scenario folder names are used otherwise
)

# Labels for plots, maps and the app, the same for every project
# (names as in the data -> wording)
pollutant_labels <- c(PM25 = "PM2.5", NO2 = "NO2", BC = "BC")
outcome_labels   <- c("Current asthma prevalence (children)" = "Annual child asthma prevalence")

load_project <- function(project) {
  f <- file.path(project_config_dir, paste0(project, ".R"))
  if (!file.exists(f)) stop("No project config found: ", f)
  user <- source(f, local = new.env())$value
  if (!is.list(user)) stop(f, " must end with a list(...).")
  unknown <- setdiff(names(user), names(project_defaults))
  if (length(unknown) > 0)
    stop("Unknown setting(s) in ", f, ": ", paste(unknown, collapse = ", "),
         "\n  Allowed: ", paste(names(project_defaults), collapse = ", "))
  cfg <- modifyList(project_defaults, user)
  cfg$project <- project
  cfg$paths <- list(
    exposure_raw = file.path("data/raw/exposure_data", project),
    processed    = file.path("data/processed", project),
    results      = file.path("results", project)
  )
  cfg
}

# -----------------------------------------------------------------------------
# Helpers (functions only; nothing is read here)
# -----------------------------------------------------------------------------
source("R/geo.R")        # census geography
source("R/outcomes.R")   # check_outcome(), impute_nearest() for baseline outcome files
