# =============================================================================
# prepare_pop_0_17_SEER.R
# County population aged 0-17 by sex and race/ethnicity, 2019 (SEER)
# Denominator for the HCAI ALRI rates (clean_alri_county_HCAI.R).
#
# Source: SEER U.S. county population estimates, single ages, California,
#   1990-2024 (https://seer.cancer.gov/popdata/download.html).
#   Fixed-width file: year 1-4, state FIPS 7-8, county FIPS 9-11, race 14,
#   Hispanic origin 15, sex 16, age 17-18, population 19-26.
# Geography: SFBA counties (config.R sfba_fips), 2010-vintage county GEOIDs.
# Race/ethnicity: IHME labels from config.R race_labels. Hispanic = Hispanic of
#   any race; the race groups are non-Hispanic only. "Total" = everyone.
#
# Output: data/raw/population_data/pop_0_17_sex_race_county_2019.csv
#   geoid, lctn_nm, age_grp, sex_grp, race_grp, year, population
# =============================================================================

library(tidyverse)

source("config.R")

in_file  <- "data/raw/population_data/ca.1990_2024.singleages.through89.90plus.txt"
out_file <- "data/raw/population_data/pop_0_17_sex_race_county_2019.csv"
yr       <- "2019"

# SEER codes -> config.R labels
seer_race_map <- c("1" = race_labels[["White"]], "2" = race_labels[["Black"]],
                   "3" = race_labels[["AIAN"]],  "4" = race_labels[["Asian"]])
seer_hisp_map <- c("0" = "Non-Hispanic", "1" = "Hispanic")
seer_sex_map  <- c("1" = "Male", "2" = "Female")

# =============================================================================
# A. Read (fixed width) and keep SFBA, 2019, ages 0-17
# =============================================================================

raw <- read_fwf(
  in_file,
  col_positions = fwf_cols(year = c(1, 4), st_fips = c(7, 8), co_fips = c(9, 11),
                           race = c(14, 14), hisp = c(15, 15), sex = c(16, 16),
                           age = c(17, 18), population = c(19, 26)),
  col_types = cols(population = col_double(), .default = col_character())
) |>
  mutate(geoid = paste0(st_fips, co_fips), age = as.integer(age)) |>
  filter(year == yr, geoid %in% sfba_fips, age <= 17)

for (v in list(list("race", seer_race_map), list("hisp", seer_hisp_map), list("sex", seer_sex_map))) {
  bad <- setdiff(unique(raw[[v[[1]]]]), names(v[[2]]))
  if (length(bad) > 0) stop("SEER ", v[[1]], " codes with no mapping: ", paste(bad, collapse = ", "))
}
if (n_distinct(raw$geoid) != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", n_distinct(raw$geoid), ".")

# =============================================================================
# B. Race/ethnicity groups (IHME), sex, and totals
# =============================================================================

pop <- raw |>
  transmute(
    geoid,
    sex_grp  = unname(seer_sex_map[sex]),
    race_grp = if_else(hisp == "1", race_labels[["Hispanic"]], unname(seer_race_map[race])),
    population
  ) |>
  group_by(geoid, sex_grp, race_grp) |>
  summarise(population = sum(population), .groups = "drop")

pop <- bind_rows(
  pop,
  pop |> group_by(geoid, race_grp) |>                         # Both sexes
    summarise(population = sum(population), .groups = "drop") |> mutate(sex_grp = "Both")
)
pop <- bind_rows(
  pop,
  pop |> group_by(geoid, sex_grp) |>                          # all races (Total)
    summarise(population = sum(population), .groups = "drop") |>
    mutate(race_grp = race_labels[["Total"]])
) |>
  mutate(lctn_nm = unname(sfba_lookup[geoid]), age_grp = "0 to 17", year = yr) |>
  select(geoid, lctn_nm, age_grp, sex_grp, race_grp, year, population) |>
  arrange(geoid, sex_grp, match(race_grp, race_grps))

stopifnot("Unexpected race_grp values" = all(pop$race_grp %in% race_grps))

message("Population 0-17 by county and race_grp (both sexes):")
pop |>
  filter(sex_grp == "Both") |>
  select(lctn_nm, race_grp, population) |>
  pivot_wider(names_from = race_grp, values_from = population) |>
  print(n = Inf, width = Inf)

write_csv(pop, out_file)
message("Written: ", out_file)
rm(raw, pop); gc()

