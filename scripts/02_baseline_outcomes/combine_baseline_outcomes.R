# =============================================================================
# combine_baseline_outcomes.R
# Combine the cleaned baseline health outcome datasets into one file for
# hia_person.R.
#
# Every cleaned file must already use (and passes check_outcome(), R/outcomes.R):
#   - per-person units: mx_name one of mx_names in config.R
#     ("deaths per person-year", "cases per person-year", "prevalence")
#   - 2010-census SFBA tracts, SFBA counties or California
#   - race_grp from config.R race_labels; sex_grp from sex_codes
#   - no aggregate age rows ("All ages", "Age-standardized")
# Nothing is converted or recoded here. Missing CIs stay missing: hia_person.R
# then uses the rate with no rate uncertainty (and reports how many).
#
# Run order: config.R -> prepare_pop_0_17_SEER.R -> cleaning scripts -> this
# script -> hia_person.R.
#
# Output: baseline_outcomes_file (config.R)
# =============================================================================

library(tidyverse)

source("config.R")

# =============================================================================
# A. Files (one per cleaned dataset)
# =============================================================================

outcome_files <- c(
  ac_tract     = "data/processed/ac_mortality_ct_tract_2020_USALEEP.csv",          # clean_ac_mortality_tract_USALEEP.R
  ac_county    = "data/processed/ac_mortality_county_2019_IHME.csv",               # clean_ac_mortality_county_IHME.R
  lcan         = "data/processed/lcan_mortality_county_2019_IHME.csv",             # clean_lcan_mortality_county_IHME.R
  ihd          = "data/processed/ihd_mortality_county_state_2019_CDC_imputed.csv", # clean_ihd_mortality_CDC.R
  asth_child   = "data/processed/child_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv",  # clean_asthma_prevalence_CHIS.R
  alri         = "data/processed/alri_county_2019_HCAI.csv",                       # clean_alri_county_HCAI.R
  asth_inc     = "data/processed/asthma_incidence_2019_IHMEGBD.csv"                # clean_asthma_incidence_GBD.R (children + adults)
  # Not used by the current run_specs; add back if adult asthma prevalence runs are turned on:
  # asth_adult   = "data/processed/adult_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv",
  # asth_places  = "data/processed/adult_currentasthma_ctract_county_2019_CDCPlaces.csv"  # cleaning script not yet updated
)

outcome_col_types <- cols(
  geoid    = col_character(),
  geolevl  = col_character(),
  lctn_nm  = col_character(),
  age_grp  = col_character(),
  sex_grp  = col_character(),
  race_grp = col_character(),
  otcm_nm  = col_character(),
  year     = col_character(),
  source   = col_character(),
  mx_name  = col_character(),
  mx       = col_double(),
  mx_lower = col_double(),
  mx_upper = col_double(),
  q_flag   = col_integer(),
  .default = col_guess()          # optional columns: n_imputed, impute_src, ...
)

# =============================================================================
# B. Load and check each file
# =============================================================================

outcomes <- imap(outcome_files, function(f, nm) {
  if (!file.exists(f)) stop("File not found: ", f, "\n  Run its cleaning script first.")
  d <- read_csv(f, col_types = outcome_col_types, show_col_types = FALSE)
  check_outcome(d, nm)
  d
})

# =============================================================================
# C. Combine and check
# =============================================================================

# Optional columns (n_imputed, impute_src) are NA for files that do not have them
all_outcomes <- bind_rows(outcomes, .id = "dataset")

check_outcome(all_outcomes, "all outcomes combined")

n_na <- sum(is.na(all_outcomes$mx) & all_outcomes$q_flag != 3L)
if (n_na > 0) stop(n_na, " rows have no rate but q_flag is not 3.")

# =============================================================================
# D. QA summaries
# =============================================================================

message("\nRows by outcome, source and geography, by race_grp:")
all_outcomes |>
  count(otcm_nm, source, geolevl, race_grp = factor(race_grp, levels = race_grps)) |>
  pivot_wider(names_from = race_grp, values_from = n, values_fill = 0) |>
  print(n = Inf, width = Inf)

message("\nq_flag by outcome and source:")
all_outcomes |>
  count(otcm_nm, source, q_flag) |>
  pivot_wider(names_from = q_flag, names_prefix = "q", values_from = n, values_fill = 0) |>
  print(n = Inf, width = Inf)

message("\nRate range by outcome and unit (all per person; median per 100,000 shown for scale):")
all_outcomes |>
  group_by(otcm_nm, source, mx_name) |>
  summarise(min        = min(mx, na.rm = TRUE),
            median     = median(mx, na.rm = TRUE),
            max        = max(mx, na.rm = TRUE),
            median_100k = round(1e5 * median(mx, na.rm = TRUE), 1),
            n_no_ci    = sum(!is.na(mx) & (is.na(mx_lower) | is.na(mx_upper))),
            .groups = "drop") |>
  print(n = Inf, width = Inf)

# =============================================================================
# E. Write
# =============================================================================

dir.create(dirname(baseline_outcomes_file), recursive = TRUE, showWarnings = FALSE)
write_csv(select(all_outcomes, -dataset), baseline_outcomes_file)
message("\nWritten: ", baseline_outcomes_file, " (", format(nrow(all_outcomes), big.mark = ","), " rows)")

rm(outcomes, all_outcomes); gc()
