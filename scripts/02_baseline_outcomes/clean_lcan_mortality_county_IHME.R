# =============================================================================
# clean_lcan_mortality_county_IHME.R
# Lung cancer mortality by county (and California), sex, race/ethnicity and
# age, 2019 (IHME)
#
# Source: IHME, US lung cancer mortality by county and race/ethnicity 2000-2019.
#   https://ghdx.healthdata.org/record/ihme-data/us-lung-cancer-county-race-ethnicity-2000-2019
#   One file per sex (Both, Female, Male).
# Geography: SFBA counties and California. No SFBA county had a code or
#   substantial boundary change between 2010 and 2019, so these are
#   2010-vintage GEOIDs.
# Units: deaths per person per year (check_outcome() warns if any rate is
#   above 1, i.e. per 1,000 or per 100,000).
# Strata: age x sex x race/ethnicity. Race/ethnicity follows IHME: Hispanic
#   (IHME "Latino", any race) is its own group; the others are non-Hispanic
#   single race. race_grp
#   holds the full labels in config.R race_labels (via ihme_race_map);
#   sex_grp uses ihme_sex_map.
# Aggregate rows ("All Ages", "Age-standardized") are removed here.
# q_flag: 0 = IHME estimate; 3 = no estimate (IHME leaves some small groups blank).
#
# Output: data/processed/lcan_mortality_county_2019_IHME.csv
#   Checked with check_outcome() (config.R) before writing.
# NOTE: "No lung cancer mortality for American Indian/Alaska Native residents of Marin and Napa counties (small cells);
# these residents were assigned the all-race county rate.
# =============================================================================

library(tidyverse)

source("config.R")

in_files <- c(
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_BOTH_Y2025M06D15.csv",
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_FEMALE_Y2025M06D15.csv",
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_MALE_Y2025M06D15.csv"
)
out_file <- "data/processed/lcan_mortality_county_2019_IHME.csv"

# =============================================================================
# A. Read (California rows only) and check codes
# =============================================================================

raw <- map_dfr(in_files, \(f) {
  if (!file.exists(f)) stop("File not found: ", f)
  read_csv(f, col_types = cols(fips = col_character()), show_col_types = FALSE) |>
    filter(str_detect(location_name, "California")) |>
    select(fips, location_name, age_name, sex_name, race_name, cause_name,
           year, metric_name, val, lower, upper)
})

unmapped_race <- setdiff(unique(raw$race_name), names(ihme_race_map))
if (length(unmapped_race) > 0)
  stop("IHME race_name values with no race code: ", paste(unmapped_race, collapse = ", "))

unmapped_sex <- setdiff(unique(raw$sex_name), names(ihme_sex_map))
if (length(unmapped_sex) > 0)
  stop("IHME sex_name values with no sex code: ", paste(unmapped_sex, collapse = ", "))

metrics <- unique(raw$metric_name)
if (length(metrics) != 1)
  stop("Expected one metric_name, found: ", paste(metrics, collapse = ", "))
message("metric_name: ", metrics)

# =============================================================================
# B. Clean
# =============================================================================

lcan <- raw |>
  filter(!age_name %in% ihme_aggregate_ages) |>
  mutate(
    geolevl = if_else(nchar(fips) <= 2, "state", "county"),   # "6" = California
    fips    = str_pad(fips, width = if_else(geolevl == "state", 2L, 5L),
                      side = "left", pad = "0")
  ) |>
  filter(fips %in% c(ca_fips, sfba_fips)) |>                  # California + SFBA counties
  transmute(
    geoid    = fips,
    geolevl,
    lctn_nm  = if_else(geolevl == "state", "California", unname(sfba_lookup[fips])),
    age_grp  = age_name,
    sex_grp  = unname(ihme_sex_map[sex_name]),
    race_grp = unname(ihme_race_map[race_name]),
    otcm_nm  = "Lung cancer mortality",
    year     = as.character(year),
    source   = "IHME",
    mx_name  = "deaths per person-year",
    mx       = val,
    mx_lower = lower,
    mx_upper = upper,
    q_flag   = if_else(is.na(val), 3L, 0L)   # 3 = no IHME estimate (small groups)
  ) |>
  arrange(geolevl, geoid, sex_grp, match(race_grp, race_grps), age_grp)

n_county <- n_distinct(lcan$geoid[lcan$geolevl == "county"])
if (n_county != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", n_county, ": ",
       paste(setdiff(sfba_fips, lcan$geoid), collapse = ", "), " missing.")
if (!ca_fips %in% lcan$geoid) stop("California (state) rows are missing.")

# =============================================================================
# C. Check and write
# =============================================================================

check_outcome(lcan, "IHME lung cancer, county + state")

message("Rows by area, sex and race_grp:")
lcan |>
  count(area = lctn_nm, sex_grp, race_grp = factor(race_grp, levels = race_grps)) |>
  pivot_wider(names_from = race_grp, values_from = n, values_fill = 0) |>
  print(n = Inf)

message("Median mx by age, both sexes, race_grp = Total (deaths per person-year):")
lcan |>
  filter(sex_grp == "Both", race_grp == "Total") |>
  group_by(age_grp) |>
  summarise(median_mx = median(mx), .groups = "drop") |>
  print(n = Inf)

write_csv(lcan, out_file)
message("Written: ", out_file, " (", format(nrow(lcan), big.mark = ","), " rows)")

rm(raw, lcan); gc()
