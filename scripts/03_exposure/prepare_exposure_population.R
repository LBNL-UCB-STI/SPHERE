# =============================================================================
# prepare_exposure_population.R
# Joins IMPACTS concentration grids to the simulated population's home locations.
# Scenario-agnostic: the project, its scenarios and its sources are all taken from
# folder and file names; nothing project-specific is coded here.
#
# Run as:  Rscript prepare_exposure_population.R <project>   (default: port_elec)
#
# Inputs
#   config.R                      study area, analysis geography, population file
#   config/projects/<project>.R   scenarios, grid_scenario, pollutant column names, plot labels
#   data/raw/exposure_data/<project>/<scenario>/**/<source>_concentrations.parquet
#     scenario = folder name (e.g. baseline, BF-06EP)
#     source   = file name minus "_concentrations.parquet", unchanged
#                (e.g. PortRelated, sfo_airport, oakland_port__and__redwood_city_port)
#     columns: aermod_cell_id, the input columns in pollutant_cols, geometry (WKB)
#   A source may be absent from some scenarios; that scenario then has no file for it.
#
# Method
#   1. Each person is assigned ONCE to a census polygon at prep_geo (default
#      "block") and to a grid cell (largest file with geometry in
#      grid_scenario).
#   2. Every concentration file is matched to people by aermod_cell_id, so each
#      person has the same cell and geoid in every output. The script stops if
#      a file lacks a cell where people live.
#   Blocks nest in block groups and tracts, so a block-level prep serves HIA
#   analyses at every level: hia_person.R takes the first 12 (block group) or
#   11 (tract) characters of the block GEOID. config.R analysis_geo is used only
#   by hia_person.R. Comparisons between scenarios (delta = test - reference)
#   are made in hia_person.R, so any two scenarios can be compared without
#   re-running prep.
#
# Outputs: data/processed/<project>/prep_<timestamp>/
#   population.parquet                ind_id, hsld_id, geoid (prep_geo level), age, sex, race,
#                                     aermod_cell_id
#   exposure/<scenario>/<source>.parquet  geoid, ind_id, one column per pollutant
#   manifest.csv                      one row per exposure file, with QA stats
#   population_qa.csv                 prep_geo; persons read, snapped, dropped, deduplicated
#   input_inventory.csv               every input file found, with schema checks
#   prep_config.rds                   resolved settings, scenarios and grid file
#
#   All files are sorted by ind_id. Use files from one prep folder only:
#   hia_person.R checks ind_id and geoid against population.parquet.
# =============================================================================

library(sf)
library(arrow)
library(dplyr)
library(readr)
library(purrr)
library(tibble)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

script_name    <- "prep"
prep_timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

# ---- A1. Project ------------------------------------------------------------
args    <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1) args[1] else "port_elec"   # default for interactive use
cfg     <- load_project(project)

# ---- A2. Paths --------------------------------------------------------------
exp_root     <- cfg$paths$exposure_raw
conc_pattern <- "_concentrations\\.parquet$"
out_dir      <- file.path(cfg$paths$processed, paste0(script_name, "_", prep_timestamp))
# out_dir is created in B4, after every input check passes.

name_ok <- function(x) grepl("^[A-Za-z0-9_-]+$", x)   # safe in file and folder names

# ---- A3. Scenarios = folders -------------------------------------------------
if (!dir.exists(exp_root)) stop("Exposure folder not found: ", exp_root)

scenarios <- cfg$scenarios
if (is.null(scenarios)) {
  scenarios <- basename(list.dirs(exp_root, recursive = FALSE))
  scenarios <- scenarios[!grepl(cfg$scenario_exclude, scenarios)]
}
if (length(scenarios) == 0) stop("No scenario folders found in ", exp_root)

missing_dirs <- scenarios[!dir.exists(file.path(exp_root, scenarios))]
if (length(missing_dirs) > 0)
  stop("Scenario folder(s) not found in ", exp_root, ": ", paste(missing_dirs, collapse = ", "))
if (any(!name_ok(scenarios)))
  stop("Scenario names may only use letters, digits, '_' and '-': ",
       paste(scenarios[!name_ok(scenarios)], collapse = ", "))
if (!cfg$grid_scenario %in% scenarios)
  stop("grid_scenario '", cfg$grid_scenario, "' is not among the scenarios.")

# ---- A4. Sources = file stems -----------------------------------------------
inventory <- map_dfr(scenarios, function(sc) {
  f <- list.files(file.path(exp_root, sc), pattern = conc_pattern,
                  recursive = TRUE, full.names = TRUE)
  tibble(scenario = sc, source = sub(conc_pattern, "", basename(f)), path = f)
})

empty_scenarios <- setdiff(scenarios, inventory$scenario)
if (length(empty_scenarios) > 0)
  stop("No concentration files in scenario folder(s): ", paste(empty_scenarios, collapse = ", "))

bad_src <- unique(inventory$source[!name_ok(inventory$source)])
if (length(bad_src) > 0)
  stop("Source names may only use letters, digits, '_' and '-': ", paste(bad_src, collapse = ", "))

dup <- inventory %>% count(scenario, key = tolower(source)) %>% filter(n > 1)
if (nrow(dup) > 0)
  stop("Same source twice in a scenario (nested folders or case): ",
       paste(dup$scenario, dup$key, sep = "/", collapse = ", "))

# ---- A5. Report -------------------------------------------------------------
message("Project: ", project, " | scenarios: ", paste(scenarios, collapse = ", "),
        " | grid from: ", cfg$grid_scenario)
message("Which sources are in which scenario:")
print(with(inventory, table(source, scenario)))

# =============================================================================
# B. Check concentration file contents (schema and row counts only)
# =============================================================================

required_cols <- c("aermod_cell_id", unname(cfg$pollutant_cols))

schema_info <- function(p) {
  ds   <- arrow::open_dataset(p)
  cols <- ds$schema$names
  tibble(n_cells      = as.integer(nrow(ds)),
         missing_cols = paste(setdiff(required_cols, cols), collapse = ", "),
         has_geometry = "geometry" %in% cols)
}
inventory <- bind_cols(inventory, map_dfr(inventory$path, schema_info))

# ---- B1. Required columns in every file ------------------------------------
bad <- filter(inventory, missing_cols != "")
if (nrow(bad) > 0)
  stop("Concentration file(s) missing column(s):\n",
       paste0("  ", bad$scenario, "/", bad$source, ": ", bad$missing_cols, collapse = "\n"))

# ---- B2. Grid file: largest file with geometry in grid_scenario ------------
grid_file <- inventory %>%
  filter(scenario == cfg$grid_scenario, has_geometry) %>%
  arrange(desc(n_cells), source) %>%
  slice(1)
if (nrow(grid_file) == 0)
  stop("No file in grid_scenario '", cfg$grid_scenario, "' has a geometry column.")
message("Grid for locating people: ", grid_file$scenario, "/", grid_file$source,
        " (", format(grid_file$n_cells, big.mark = ","), " cells)")

# ---- B3. Sources not in every scenario (information only) ------------------
partial <- inventory %>% count(source, name = "n_scenarios") %>% filter(n_scenarios < length(scenarios))
if (nrow(partial) > 0)
  message("Sources not in every scenario (no exposure file where absent): ",
          paste(partial$source, collapse = ", "))

# ---- B4. Create output folder and record inputs ----------------------------
dir.create(file.path(out_dir, "exposure"), recursive = TRUE, showWarnings = FALSE)
write_csv(inventory, file.path(out_dir, "input_inventory.csv"))
prep_record <- modifyList(cfg, list(prep_timestamp = prep_timestamp, scenarios = scenarios,
                                    grid_file = grid_file$path))
saveRDS(prep_record, file.path(out_dir, "prep_config.rds"))

# =============================================================================
# C. Population (once) — recode and locate homes
# =============================================================================

pop <- read_csv(population_file, show_col_types = FALSE) %>%
  select(person_id, household_id, age, sex, hispanic, race_id, home_x, home_y) %>%
  mutate(
    # IHME race/ethnicity, labels from config.R race_labels (must match race_grp
    # in the baseline outcome data). "Other" (non-Hispanic other or multiple
    # races) has no IHME rate: hia_person.R gives it the Total rate.
    race = case_when(
      hispanic == 1            ~ race_labels[["Hispanic"]],
      race_id == 1             ~ race_labels[["White"]],
      race_id == 2             ~ race_labels[["Black"]],
      race_id %in% c(3, 4, 5)  ~ race_labels[["AIAN"]],
      race_id %in% c(6, 7)     ~ race_labels[["Asian"]],
      race_id %in% c(8, 9)     ~ "Other",
      TRUE                     ~ NA_character_
    ),
    sex = recode(as.character(sex), "1" = "Male", "2" = "Female")
  ) %>%
  select(ind_id = person_id, hsld_id = household_id, age, sex, race, home_x, home_y) %>%
  st_as_sf(coords = c("home_x", "home_y"), crs = pop_crs) %>%
  st_transform(cfg$grid_crs)

n_pop <- nrow(pop)

if (anyDuplicated(pop$ind_id))
  stop("Population file has duplicate person_id values: ",
       sum(duplicated(pop$ind_id)), " rows.")

n_race_na <- sum(is.na(pop$race))
n_sex_bad <- sum(!pop$sex %in% c("Male", "Female"))
if (n_race_na + n_sex_bad > 0)
  warning(sprintf("Unrecognised codes: race NA for %s persons, sex not 1/2 for %s persons.",
                  format(n_race_na, big.mark = ","), format(n_sex_bad, big.mark = ",")),
          call. = FALSE, immediate. = TRUE)

# =============================================================================
# D. Census geography (once) — blocks by default, so one prep serves every level
# =============================================================================

# prep_geo: the finest level the HIA can use with this prep. "block" (default)
# serves block, block-group and tract analyses. "tract" is faster but serves
# tract analyses only.
prep_geo   <- "block"
snap_max_m <- 500   # homes outside every land polygon are snapped to the nearest one within this distance

stopifnot(prep_geo %in% c("tract", "block_group", "block"))
prep_geo_len <- geoid_nchar[[prep_geo]]

# Exact (unclipped) TIGER/Line polygons at prep_geo from R/geo.R, in the grid
# CRS. Blocks: land blocks only (water-only blocks have no residents); homes
# outside a land block are snapped to the nearest one below.
geo <- switch(prep_geo,
              block = load_sfba_blocks(land_only = TRUE),
              load_sfba_geo(prep_geo, map = FALSE)) %>%
  st_transform(cfg$grid_crs) %>%
  select(geoid = GEOID)

if (any(nchar(geo$geoid) != prep_geo_len))
  stop("Some ", prep_geo, " GEOIDs are not ", prep_geo_len, " characters long.")

pop_geo <- st_join(pop, geo, join = st_intersects, left = TRUE)   # keep everyone for now

no_geo    <- is.na(pop_geo$geoid)
n_snapped <- 0L
if (any(no_geo)) {
  near <- st_nearest_feature(pop_geo[no_geo, ], geo)
  dist <- as.numeric(st_distance(pop_geo[no_geo, ], geo[near, ], by_element = TRUE))
  ok   <- dist <= snap_max_m
  pop_geo$geoid[which(no_geo)[ok]] <- geo$geoid[near[ok]]
  n_snapped <- sum(ok)
  message(sprintf("Snapped %d persons to nearest %s (max %.0f m); %d left unassigned.",
                  n_snapped, prep_geo, max(c(0, dist[ok])), sum(!ok)))
  pop_geo <- pop_geo %>% filter(!is.na(geoid))
}

n_boundary_dup <- sum(duplicated(pop_geo$ind_id))
pop_geo <- pop_geo %>% distinct(ind_id, .keep_all = TRUE)   # one match for homes on a boundary

pop_qa <- tibble(
  prep_geo       = prep_geo,
  tiger_year     = tiger_year,
  n_pop          = n_pop,
  n_snapped      = n_snapped,
  n_dropped      = n_pop - nrow(pop_geo),
  n_boundary_dup = n_boundary_dup,
  n_race_na      = n_race_na,
  n_sex_bad      = n_sex_bad
)
message(sprintf("Persons: %s | outside SFBA %ss (dropped): %s | on boundaries (deduplicated): %s",
                format(n_pop, big.mark = ","), prep_geo,
                format(pop_qa$n_dropped, big.mark = ","),
                format(n_boundary_dup, big.mark = ",")))

rm(pop, geo); gc()

# =============================================================================
# E. Person -> grid cell (once, from the grid file chosen in B2)
# =============================================================================

read_grid <- function(path) {
  read_parquet(path, col_select = c("aermod_cell_id", "geometry")) %>%
    mutate(geometry = st_as_sfc(structure(as.list(geometry), class = "WKB"),
                                crs = cfg$grid_crs)) %>%
    st_as_sf()
}

grid <- read_grid(grid_file$path)

if (anyDuplicated(grid$aermod_cell_id))
  stop("Grid file has duplicate aermod_cell_id values: ", grid_file$path)

person_cell <- st_join(pop_geo, grid, join = st_intersects, left = FALSE) %>%
  st_drop_geometry()

n_cell_dup  <- sum(duplicated(person_cell$ind_id))
person_cell <- person_cell %>%
  distinct(ind_id, .keep_all = TRUE) %>%   # homes on a cell edge
  arrange(ind_id)                          # every output file uses this row order

pop_qa <- pop_qa %>%
  mutate(n_outside_grid = nrow(pop_geo) - nrow(person_cell),
         n_cell_dup     = n_cell_dup,
         n_final        = nrow(person_cell))

message(sprintf("Persons outside the grid (dropped): %s | on cell edges (deduplicated): %s",
                format(pop_qa$n_outside_grid, big.mark = ","),
                format(n_cell_dup, big.mark = ",")))

cells_used <- unique(person_cell$aermod_cell_id)
rm(pop_geo, grid); gc()

# =============================================================================
# F. Population file (once)
# =============================================================================

f_pop <- file.path(out_dir, "population.parquet")
write_parquet(person_cell %>% select(ind_id, hsld_id, geoid, age, sex, race, aermod_cell_id),
              f_pop)
write_csv(pop_qa, file.path(out_dir, "population_qa.csv"))

message(sprintf("\nSaved %s (%s persons, %s %ss)", f_pop,
                format(nrow(person_cell), big.mark = ","),
                format(n_distinct(person_cell$geoid), big.mark = ","), prep_geo))

# =============================================================================
# G. Read one concentration file (cells where people live only)
# =============================================================================

pollutants <- names(cfg$pollutant_cols)   # output names, e.g. PM25, NO2, BC

read_conc <- function(path, label) {
  conc <- read_parquet(path, col_select = c("aermod_cell_id", unname(cfg$pollutant_cols))) %>%
    rename(all_of(cfg$pollutant_cols))
  if (anyDuplicated(conc$aermod_cell_id))
    stop(label, ": duplicated aermod_cell_id in concentration file.")
  miss <- setdiff(cells_used, conc$aermod_cell_id)
  if (length(miss) > 0)
    stop(label, ": ", length(miss), " grid cells used by the population are missing — ",
         "this file's grid differs from the grid used to locate people.")
  conc %>% filter(aermod_cell_id %in% cells_used)
}

# =============================================================================
# H. One slim exposure file per scenario x source
# =============================================================================

inventory <- inventory %>% arrange(match(scenario, scenarios), source)
manifest  <- vector("list", nrow(inventory))

for (i in seq_len(nrow(inventory))) {
  sc <- inventory$scenario[i]
  s <- inventory$source[i]
  if (i == 1 || sc != inventory$scenario[i - 1]) message(sprintf("\n=== %s ===", sc))

  conc <- read_conc(inventory$path[i], paste0(sc, "/", s))
  idx  <- match(person_cell$aermod_cell_id, conc$aermod_cell_id)   # every cell present (read_conc)

  exp <- bind_cols(
    tibble(geoid = person_cell$geoid, ind_id = person_cell$ind_id),
    conc[idx, pollutants]
  )

  rel_path <- file.path("exposure", sc, paste0(s, ".parquet"))
  dir.create(file.path(out_dir, "exposure", sc), recursive = TRUE, showWarnings = FALSE)
  write_parquet(exp, file.path(out_dir, rel_path))

  q <- exp %>%
    summarise(
      scenario      = sc,
      source        = s,
      file          = rel_path,
      input_path    = inventory$path[i],
      n_cells_input = inventory$n_cells[i],
      n_persons     = n(),
      n_missing     = sum(!complete.cases(pick(all_of(pollutants)))),
      across(all_of(pollutants),
             list(mean  = ~ mean(.x, na.rm = TRUE),
                  max   = ~ max(.x, na.rm = TRUE),
                  n_neg = ~ sum(.x < 0, na.rm = TRUE)))
    )
  manifest[[i]] <- q

  means <- unlist(q[paste0(pollutants, "_mean")])
  message(sprintf("%-48s missing %d | mean %s", s, q$n_missing,
                  paste(sprintf("%s %.4g", pollutants, means), collapse = "  ")))

  rm(conc, exp); gc()
}

# =============================================================================
# I. Manifest and QA
# =============================================================================

manifest_tbl <- bind_rows(manifest)
write_csv(manifest_tbl, file.path(out_dir, "manifest.csv"))

message("\n=== Population-mean concentrations by scenario x source ===")
print(manifest_tbl %>% select(scenario, source, n_missing, ends_with("_mean")), n = Inf, width = Inf)

# Grid size: all input files are expected to share one grid
if (n_distinct(manifest_tbl$n_cells_input) > 1)
  warning("Input files have different numbers of grid cells — see n_cells_input in manifest.csv.",
          call. = FALSE)

# Whole scenarios that look identical (same sources, same means) usually mean a copied folder.
# Individual unchanged sources repeating across scenarios are expected and not flagged.
scenario_sig <- manifest_tbl %>%
  select(scenario, source, ends_with("_mean")) %>%
  arrange(scenario, source) %>%
  group_by(scenario) %>%
  summarise(sig = paste(unlist(pick(everything())), collapse = "|"), .groups = "drop")
dup_scenarios <- scenario_sig %>% group_by(sig) %>% filter(n() > 1)
if (nrow(dup_scenarios) > 0)
  warning("Scenarios with identical concentrations for every source (check inputs): ",
          paste(dup_scenarios$scenario, collapse = ", "), call. = FALSE)

if (any(manifest_tbl$n_missing > 0))
  warning("Some persons have missing concentrations — see n_missing in manifest.csv.",
          call. = FALSE)

message("\nDone. Prep folder for exposure_loaders.R: ", out_dir)
