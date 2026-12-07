# =============================================================================
# clean_ac_mortality_county_IHME.R
# All-cause mortality by county, race/ethnicity and age, 2019 (IHME)
#
# Source: IHME, United States Causes of Death and Life Expectancy by County,
#   Race, and Ethnicity 2000-2019.
#   https://ghdx.healthdata.org/record/ihme-data/united-states-causes-death-life-expectancy-by-county-race-ethnicity-2000-2019
# Geography: counties. SFBA county FIPS codes are unchanged between 2010 and
#   2019, so these are 2010-vintage county GEOIDs.
# Units: val, lower, upper as deaths per person per year (check_outcome()
#   warns if any rate is above 1, i.e. per 1,000 or per 100,000).
# Strata: age x race/ethnicity, both sexes. Race/ethnicity follows IHME:
#   Hispanic (IHME "Latino", any race) is its own group; the others are
#   non-Hispanic single race.
#   race_grp holds the full labels in config.R race_labels (via ihme_race_map);
#   sex_grp uses ihme_sex_map.
# Aggregate rows ("All Ages", "Age-standardized") are removed here.
#
# Output: data/processed/ac_mortality_county_2019_IHME.csv
#   Checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)

source("config.R")

in_file  <- "data/raw/baseline_health_outcomes/IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV"
out_file <- "data/processed/ac_mortality_county_2019_IHME.csv"

# =============================================================================
# A. Read
# =============================================================================

raw <- read_csv(in_file, col_types = cols(fips = col_character()), show_col_types = FALSE)

unmapped_race <- setdiff(unique(raw$race_name), names(ihme_race_map))
if (length(unmapped_race) > 0)
  stop("IHME race_name values with no race code: ", paste(unmapped_race, collapse = ", "))

unmapped_sex <- setdiff(unique(raw$sex_name), names(ihme_sex_map))
if (length(unmapped_sex) > 0)
  stop("IHME sex_name values with no sex code: ", paste(unmapped_sex, collapse = ", "))

# =============================================================================
# B. Clean
# =============================================================================

acm <- raw |>
  filter(!age_name %in% ihme_aggregate_ages) |>
  mutate(fips = str_pad(fips, width = 5, side = "left", pad = "0")) |>
  filter(fips %in% sfba_fips) |>                        # SFBA counties, by FIPS
  transmute(
    geoid    = fips,
    geolevl  = "county",
    lctn_nm  = unname(sfba_lookup[fips]),               # county name from config.R
    age_grp  = age_name,
    sex_grp  = unname(ihme_sex_map[sex_name]),
    race_grp = unname(ihme_race_map[race_name]),
    otcm_nm  = "All-cause mortality",
    year     = as.character(year),
    source   = "IHME",
    mx_name  = "deaths per person-year",
    mx       = val,
    mx_lower = lower,
    mx_upper = upper,
    q_flag   = if_else(is.na(val), 3L, 0L)   # 3 = no IHME estimate (small groups)
  ) |>
  arrange(geoid, match(race_grp, race_grps), age_grp)

if (n_distinct(acm$geoid) != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", n_distinct(acm$geoid), ": ",
       paste(setdiff(sfba_fips, acm$geoid), collapse = ", "), " missing.")

# =============================================================================
# C. Check and write
# =============================================================================

check_outcome(acm, "IHME all-cause, county")

message("Rows by county and race_grp:")
acm |>
  count(county = lctn_nm, race_grp = factor(race_grp, levels = race_grps)) |>
  pivot_wider(names_from = race_grp, values_from = n, values_fill = 0) |>
  print(n = Inf)

message("Median mx by age, race_grp = Total (deaths per person-year):")
acm |>
  filter(race_grp == "Total") |>
  group_by(age_grp) |>
  summarise(median_mx = median(mx), .groups = "drop") |>
  print(n = Inf)

write_csv(acm, out_file)
message("Written: ", out_file, " (", format(nrow(acm), big.mark = ","), " rows)")

rm(raw, acm); gc()
