# =============================================================================
# clean_adult_asthma_prevalence_CDCPlaces.R
# Current asthma prevalence, adults 18+, by census tract and county (CDC PLACES)
#
# Source: CDC PLACES 2021 release (model year 2019), crude prevalence with 95% CI,
#   Socrata API (data.cdc.gov):
#     tracts   373s-ayzu
#     counties pqpp-u99h
#   Read from places_raw_files (data/raw/...). A file that does not exist is
#   downloaded through the API (California, CASTHMA, crude prevalence) and saved
#   there, so later runs (and results) do not change if the release is revised.
#   Two layouts are read, with any capitalisation of column names:
#     long  one row per area x measure (API download; "Local Data for Better
#           Health" CSV): LocationID, MeasureId, Data_Value_Type, Data_Value,
#           Low_Confidence_Limit, High_Confidence_Limit
#     wide  one row per tract ("GIS Friendly Format" CSV): TractFIPS,
#           CASTHMA_CrudePrev, CASTHMA_Crude95CI ("(lower, upper)")
#
# Geography: SFBA tracts and counties. The 2021 PLACES release uses 2010-census
#   tracts, the same definitions as config.R; check_outcome() stops on any tract
#   that is not a 2010 SFBA tract (e.g. if a later release with 2020 tracts is
#   used by mistake).
# Units: proportion (PLACES percentages / 100), mx_name "prevalence".
# Strata: adults 18+ ("18 plus", the "CDC Places" age lookup in hia_person.R),
#   both sexes, race_grp = race_labels[["Total"]].
# q_flag: 0 = published estimate; 3 = no estimate in PLACES for that area.
#
# Output: data/processed/adult_currentasthma_ctract_county_2019_CDCPlaces.csv
#   Checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)
library(httr)
library(jsonlite)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

endpoints <- c(
  tract  = "https://data.cdc.gov/resource/373s-ayzu.json",
  county = "https://data.cdc.gov/resource/pqpp-u99h.json"
)
places_raw_files <- c(
  tract  = "data/raw/baseline_health_outcomes/PLACES__Census_Tract_Data_(GIS_Friendly_Format),_2021_release_20260402.csv",
  county = "data/raw/baseline_health_outcomes/PLACES__Local_Data_for_Better_Health,_County_Data_2021_release_20260402.csv"
)
out_file <- "data/processed/adult_current_asthma_ctract_county_2019_CDCPlaces.csv"

ca_state   <- "CA"
measure_id <- "CASTHMA"
mx_type    <- "Crude prevalence"
batch_size <- 50000

# Long-format PLACES field names (lower case; the file's names are lower-cased
# before matching). Check the API with: GET(paste0(endpoint, "?$limit=1"))
fields <- c(
  geoid    = "locationid",
  lctn_nm  = "locationname",
  state    = "stateabbr",
  measure  = "measureid",
  mx       = "data_value",
  mx_type  = "data_value_type",
  mx_lower = "low_confidence_limit",
  mx_upper = "high_confidence_limit"
)

# =============================================================================
# B. Raw data: saved file, or API download (saved for later runs)
# =============================================================================

download_places <- function(endpoint) {
  where <- sprintf("%s='%s' AND %s='%s' AND %s='%s'",
                   fields[["state"]], ca_state, fields[["measure"]], measure_id,
                   fields[["mx_type"]], mx_type)
  out <- list(); offset <- 0
  repeat {
    resp <- GET(endpoint, query = list(`$select` = paste(fields, collapse = ","),
                                       `$where`  = where,
                                       `$limit`  = as.integer(batch_size),
                                       `$offset` = as.integer(offset)))
    if (http_error(resp))
      stop(sprintf("PLACES API request failed: HTTP %d\n%s", status_code(resp),
                   content(resp, as = "text", encoding = "UTF-8")))
    batch <- content(resp, as = "text", encoding = "UTF-8") |> fromJSON(flatten = TRUE) |> as_tibble()
    if (nrow(batch) == 0) break
    out[[length(out) + 1]] <- batch
    if (nrow(batch) < batch_size) break
    offset <- offset + batch_size
  }
  bind_rows(out)
}

# Read the saved file (or download and save it); return the raw table
read_places <- function(level) {
  f <- places_raw_files[[level]]
  if (file.exists(f)) {
    d <- read_csv(f, col_types = cols(.default = col_character()), show_col_types = FALSE)
    message(sprintf("Read %d PLACES %s rows from %s", nrow(d), level, f))
  } else {
    message("No saved PLACES ", level, " file (", f, "); downloading...")
    d <- download_places(endpoints[[level]]) |> mutate(across(everything(), as.character))
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    write_csv(d, f)
    message(sprintf("Downloaded %d rows; saved to %s", nrow(d), f))
  }
  d
}

# Either layout -> one row per area: geoid, mx, mx_lower, mx_upper (percent)
standardise_places <- function(raw, level) {
  names(raw) <- tolower(names(raw))
  wide_prev  <- tolower(paste0(measure_id, "_CrudePrev"))
  wide_ci    <- tolower(paste0(measure_id, "_Crude95CI"))

  if (all(c("tractfips", wide_prev, wide_ci) %in% names(raw))) {
    # Wide (GIS friendly): one row per tract, CI as "(lower, upper)"
    ci <- str_match(raw[[wide_ci]], "([0-9.]+)\\s*,\\s*([0-9.]+)")
    out <- tibble(geoid    = raw[["tractfips"]],
                  mx       = parse_number(raw[[wide_prev]]),
                  mx_lower = as.numeric(ci[, 2]),
                  mx_upper = as.numeric(ci[, 3]),
                  state    = raw[["stateabbr"]])
  } else if (all(unname(fields) %in% names(raw))) {
    # Long: one row per area x measure x value type
    out <- raw |>
      filter(.data[[fields[["measure"]]]] == measure_id,
             .data[[fields[["mx_type"]]]] == mx_type) |>
      transmute(geoid    = .data[[fields[["geoid"]]]],
                mx       = parse_number(.data[[fields[["mx"]]]]),
                mx_lower = parse_number(.data[[fields[["mx_lower"]]]]),
                mx_upper = parse_number(.data[[fields[["mx_upper"]]]]),
                state    = .data[[fields[["state"]]]])
  } else {
    stop("PLACES ", level, " file is in neither the long nor the wide (GIS friendly) layout.",
         "\n  Long needs: ", paste(fields, collapse = ", "),
         "\n  Wide needs: tractfips, ", wide_prev, ", ", wide_ci,
         "\n  Columns found: ", paste(names(raw), collapse = ", "))
  }
  out |> filter(state == ca_state) |> select(-state)
}

# =============================================================================
# C. Clean
# =============================================================================

clean_places <- function(std, level) {
  d <- std |>
    mutate(geoid    = str_pad(geoid, geoid_nchar[[level]], side = "left", pad = "0"),
           mx       = mx       / 100,                                  # percent -> proportion
           mx_lower = mx_lower / 100,
           mx_upper = mx_upper / 100) |>
    filter(substr(geoid, 1, 5) %in% sfba_fips)                       # SFBA tracts / counties

  if (anyDuplicated(d$geoid)) stop("PLACES ", level, ": duplicated geoids.")

  d |>
    mutate(
      geolevl  = level,
      lctn_nm  = if (level == "county") unname(sfba_lookup[geoid])
                 else paste(unname(sfba_lookup[substr(geoid, 1, 5)]), "tract", substr(geoid, 6, 11)),
      age_grp  = "18 plus",
      sex_grp  = "Both",
      race_grp = race_labels[["Total"]],
      otcm_nm  = "Current asthma prevalence (adults)",
      year     = "2019",
      source   = "CDC Places",
      mx_name  = "prevalence",
      q_flag   = if_else(is.na(mx), 3L, 0L)                          # 3 = no PLACES estimate
    ) |>
    select(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp,
           otcm_nm, year, source, mx_name, mx, mx_lower, mx_upper, q_flag) |>
    arrange(geoid)
}

places <- map(c(tract = "tract", county = "county"),
              \(lv) clean_places(standardise_places(read_places(lv), lv), lv))

if (nrow(places$county) != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", nrow(places$county), ".")

# =============================================================================
# D. Check and write
# =============================================================================

out <- bind_rows(places$tract, places$county)
check_outcome(out, "CDC PLACES adult asthma, tract + county")

message("Rows by geography and q_flag:")
print(count(out, geolevl, q_flag))
message("Prevalence (%) by geography:")
out |>
  group_by(geolevl) |>
  summarise(min = 100 * min(mx, na.rm = TRUE), median = 100 * median(mx, na.rm = TRUE),
            max = 100 * max(mx, na.rm = TRUE), .groups = "drop") |>
  print()

write_csv(out, out_file)
message("Written: ", out_file, " (", format(nrow(out), big.mark = ","), " rows)")

rm(places, out); gc()
