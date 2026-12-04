# =============================================================================
# clean_ac_mortality_tract_USALEEP.R
# All-cause mortality by census tract and age (USALEEP, BenMAP-ready file)
#
# Source: U.S. Small-area Life Expectancy Estimates Project (USALEEP), abridged
#   period life tables for 2010-2015, as prepared for BenMAP (2020 estimates:
#   2010-2015 rates updated to the 2020 population).
# Geography: 2010 census tracts (= 2019 TIGER/Line vintage used in config.R).
#   Row = state-county FIPS (5 digits), Column = tract code (6 digits).
# Units: deaths per person per year. Pooling 2010-2015 adds deaths and
#   person-years alike, so the rate is already annual — no division by 5.
# Strata: age only. race_grp = "Total", sex_grp = "Both".
# All tracts are kept, including water-only tracts (codes 99xxxx). No one is
#   assigned to them (the prep uses land blocks), so their rates are never used.
#
# Output: data/processed/ac_mortality_ct_tract_2020_USALEEP.csv
#   Checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)

source("config.R")

in_file  <- "data/raw/baseline_health_outcomes/BenMAP_Ready_USALEEP_AllCauseRates_2020.csv"
out_file <- "data/processed/ac_mortality_ct_tract_2020_USALEEP.csv"

# =============================================================================
# A. Read
# =============================================================================

raw <- read_csv(in_file,
                col_types = cols(Row = col_character(), Column = col_character()),
                show_col_types = FALSE)

# =============================================================================
# B. Age bands: USALEEP Start/End Age -> age_grp (matches the "USALEEP" age
#    lookup in hia_person.R). Any other band stops the script.
# =============================================================================

usaleep_ages <- tribble(
  ~start, ~end, ~age_grp,
       0,    0, "<1 year",
       1,    4, "1 to 4",
       5,   14, "5 to 14",
      15,   24, "15 to 24",
      25,   34, "25 to 34",
      35,   44, "35 to 44",
      45,   54, "45 to 54",
      55,   64, "55 to 64",
      65,   74, "65 to 74",
      75,   84, "75 to 84",
      85,   99, "85 to 99"
)

raw <- raw |>
  left_join(usaleep_ages, by = c("Start Age" = "start", "End Age" = "end"))

unknown_ages <- raw |> filter(is.na(age_grp)) |> distinct(`Start Age`, `End Age`)
if (nrow(unknown_ages) > 0)
  stop("Unrecognised USALEEP age bands: ",
       paste(unknown_ages$`Start Age`, unknown_ages$`End Age`, sep = "-", collapse = ", "))

# =============================================================================
# C. Clean
# =============================================================================

ac <- raw |>
  mutate(
    Row    = str_pad(Row,    width = 5, side = "left", pad = "0"),
    Column = str_pad(Column, width = 6, side = "left", pad = "0"),
    geoid  = paste0(Row, Column)
  ) |>
  filter(str_sub(geoid, 1, 5) %in% sfba_fips) |>      # SFBA tracts
  transmute(
    geoid,
    geolevl  = "tract",
    lctn_nm  = paste(unname(sfba_lookup[Row]), "tract", Column),
    age_grp,
    sex_grp  = "Both",
    race_grp = race_labels[["Total"]],                  # USALEEP has no race detail
    otcm_nm  = "All-cause mortality",
    year     = "2020",
    source   = "USALEEP",
    mx_name  = "deaths per person-year",
    mx       = Value,
    mx_lower = NA_real_,                                # no intervals in the file
    mx_upper = NA_real_,
    q_flag   = 0L
  ) |>
  arrange(geoid, match(age_grp, usaleep_ages$age_grp))


# =============================================================================
# D. Check and write
# =============================================================================

check_outcome(ac, "USALEEP all-cause, tract")

message("Median mx by age (deaths per person-year):")
ac |>
  group_by(age_grp = factor(age_grp, levels = usaleep_ages$age_grp)) |>
  summarise(median_mx = median(mx), n_tracts = n(), .groups = "drop") |>
  print(n = Inf)

write_csv(ac, out_file)
message("Written: ", out_file, " (", format(nrow(ac), big.mark = ","), " rows)")

rm(raw, ac); gc()
