# =============================================================================
# clean_alri_county_HCAI.R
# Acute lower respiratory infection (ALRI), children 0-17, by county, sex and
# race/ethnicity, 2019 (HCAI)
#
# Source: HCAI Patient Discharge (PDD) and Emergency Department and Ambulatory
#   Surgery (EDAS) datasets, custom request CS3044. ED visits and
#   hospitalizations with a primary ICD-10 diagnosis of ALRI (J09-J18, J20-J22).
# Denominator: SEER 2019 population aged 0-17 (prepare_pop_0_17_SEER.R).
#
# Units: ED visits + hospitalizations per person per year (an annual rate, not
#   a prevalence).
# Geography: SFBA counties, 2010-vintage county GEOIDs from config.R
#   (sfba_lookup; HCAI gives county names).
# Race/ethnicity: IHME labels from config.R race_labels via hcai_race_map.
#   HCAI "Hispanic" = Hispanic of any race; the race groups are non-Hispanic.
#   HCAI "Other" (incl. American Indian / Alaskan Native) has no population
#   denominator: it counts toward Total but gets no rate of its own. Visits of
#   unknown sex count toward Both only.
#
# Suppression: HCAI reports counts of 1-10 as "<11". Each suppressed cell is
#   treated as a Poisson count with mean supp_lambda (5.5, the midpoint of
#   1-10) truncated to 1-10: mean 5.36, variance 4.49. This builds in what is
#   known (the count is 1-10) and Poisson variation, as the 1-9 limit does in
#   clean_ihd_mortality_CDC.R.
# Rows (county x sex x race) sum ED visits and hospitalizations across cells:
#   count    = sum of observed counts and suppressed-cell means
#   variance = sum of observed counts (Poisson) and suppressed-cell variances
# q_flag (pipeline-wide convention, as in clean_ihd_mortality_CDC.R):
#   0 = reliable
#   1 = includes suppressed cells and the minimum possible count (each "<11"
#       cell = 1) is < 20
#   2 = fewer than 20 visits — use with caution
#   3 = no population denominator
# CI: rows with no suppressed cells: exact Poisson CI for the count, divided by
#   the population. Rows with suppressed cells: log-scale CI from the summed
#   variance, rate x exp(+/- 1.96 x SD / count), as in clean_ihd_mortality_CDC.R.
#
# Output: data/processed/alri_county_2019_HCAI.csv (rates only, no counts)
#   Checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)

source("config.R")

in_file  <- "data/raw/baseline_health_outcomes/ALRI_2019_CS3044.csv"
pop_file <- "data/raw/population_data/pop_0_17_sex_race_county_2019.csv"
out_file <- "data/processed/alri_county_2019_HCAI.csv"

supp_label       <- "<11"
supp_lo          <- 1
supp_hi          <- 10
supp_lambda      <- (supp_lo + supp_hi) / 2   # Poisson mean before truncation to 1-10
unreliable_below <- 20

# HCAI Race -> race_labels (config.R). "Other" is kept for Total only.
hcai_race_map <- c(
  "White"                  = race_labels[["White"]],
  "Black"                  = race_labels[["Black"]],
  "Asian/Pacific Islander" = race_labels[["Asian"]],
  "Hispanic"               = race_labels[["Hispanic"]],
  "Other"                  = "Other"
)
hcai_sex_map <- c("Male" = "Male", "Female" = "Female")   # anything else: Both only

pois_lo <- function(x) if_else(x > 0, qchisq(0.025, 2 * x) / 2, 0)
pois_hi <- function(x) qchisq(0.975, 2 * (x + 1)) / 2

# Mean and variance of a Poisson(lambda) count truncated to [lo, hi]
trunc_pois <- function(lambda, lo, hi) {
  k <- lo:hi
  p <- dpois(k, lambda); p <- p / sum(p)
  m <- sum(k * p)
  c(mean = m, var = sum((k - m)^2 * p))
}
supp_tp <- trunc_pois(supp_lambda, supp_lo, supp_hi)
message(sprintf("Suppressed cell: Poisson(%.1f) truncated to %d-%d -> mean %.2f, variance %.2f",
                supp_lambda, supp_lo, supp_hi, supp_tp[["mean"]], supp_tp[["var"]]))

# =============================================================================
# A. Read and recode
# =============================================================================

raw <- read_csv(in_file, col_types = cols(.default = col_character()),
                locale = locale(encoding = "UTF-8"), show_col_types = FALSE)

bad_race <- setdiff(unique(raw$Race), names(hcai_race_map))
if (length(bad_race) > 0) stop("HCAI Race values with no mapping: ", paste(bad_race, collapse = ", "))
bad_cty <- setdiff(unique(raw$County), sfba_names)
if (length(bad_cty) > 0) stop("HCAI County values not in config.R sfba_names: ", paste(bad_cty, collapse = ", "))
other_sex <- setdiff(unique(raw$Sex), names(hcai_sex_map))
if (length(other_sex) > 0) message("Sex values counted toward Both only: ", paste(other_sex, collapse = ", "))

cases <- raw |>
  transmute(
    geoid    = names(sfba_lookup)[match(County, sfba_lookup)],
    sex_grp  = coalesce(unname(hcai_sex_map[Sex]), "Unknown"),
    race_grp = unname(hcai_race_map[Race]),
    supp     = `Number of Cases` == supp_label,
    n_obs    = suppressWarnings(parse_number(`Number of Cases`)),   # allows "1,234"
    n_pt     = if_else(supp, supp_tp[["mean"]], n_obs),
    n_var    = if_else(supp, supp_tp[["var"]],  n_obs),               # observed: Poisson
    n_min    = if_else(supp, supp_lo,          n_obs)
  )
if (anyNA(cases$n_pt)) stop("Non-numeric case counts other than '", supp_label, "'.")
cases <- cases |> select(-n_obs) |> mutate(n_supp = as.integer(supp))

# =============================================================================
# B. Sum ED visits and hospitalizations; add Both sexes and Total race
# =============================================================================

sum_counts <- function(d, ...) {
  d |> group_by(...) |>
    summarise(n_pt = sum(n_pt), n_var = sum(n_var), n_min = sum(n_min),
              n_supp = sum(n_supp), .groups = "drop") |>
    mutate(supp = n_supp > 0)
}

by_sex_race <- sum_counts(cases, geoid, sex_grp, race_grp)
both        <- sum_counts(cases, geoid, race_grp) |> mutate(sex_grp = "Both")
cells       <- bind_rows(by_sex_race, both)
total_race  <- sum_counts(cells, geoid, sex_grp) |>              # all races, incl. Other
  mutate(race_grp = race_labels[["Total"]])

counts <- bind_rows(cells, total_race) |>
  filter(sex_grp != "Unknown", race_grp != "Other")   # no denominator for these

# =============================================================================
# C. Rates
# =============================================================================

pop <- read_csv(pop_file, col_types = cols(geoid = col_character(), population = col_double(),
                                           .default = col_character()),
                show_col_types = FALSE) |>
  select(geoid, sex_grp, race_grp, population)

alri <- counts |>
  left_join(pop, by = c("geoid", "sex_grp", "race_grp")) |>
  mutate(
    q_flag = case_when(
      is.na(population) | population <= 0     ~ 3L,
      supp & n_min < unreliable_below          ~ 1L,
      n_pt < unreliable_below                  ~ 2L,
      TRUE                                     ~ 0L
    ),
    mx       = if_else(q_flag == 3L, NA_real_, n_pt / population),
    se_log   = sqrt(n_var) / n_pt,
    mx_lower = case_when(q_flag == 3L ~ NA_real_,
                         !supp        ~ pois_lo(n_pt) / population,
                         TRUE         ~ mx * exp(-1.96 * se_log)),
    mx_upper = case_when(q_flag == 3L ~ NA_real_,
                         !supp        ~ pois_hi(n_pt) / population,
                         TRUE         ~ mx * exp(1.96 * se_log))
  ) |>
  transmute(
    geoid,
    geolevl  = "county",
    lctn_nm  = unname(sfba_lookup[geoid]),
    age_grp  = "0 to 17",
    sex_grp, race_grp,
    otcm_nm  = "Acute lower respiratory infection (children)",
    year     = "2019",
    source   = "HCAi",
    mx_name  = "cases per person-year",
    mx, mx_lower, mx_upper, q_flag
  ) |>
  arrange(geoid, sex_grp, match(race_grp, race_grps))

if (any(alri$q_flag == 3L))
  warning(sum(alri$q_flag == 3L), " ALRI cells have no population denominator (q_flag 3).",
          call. = FALSE)

# =============================================================================
# D. Check and write
# =============================================================================

check_outcome(alri, "HCAI ALRI, county")

message("q_flag by sex and race_grp:")
alri |>
  count(sex_grp, race_grp = factor(race_grp, levels = race_grps), q_flag) |>
  print(n = Inf)

message("Rate (visits per 1,000 children per year), both sexes:")
alri |>
  filter(sex_grp == "Both") |>
  select(lctn_nm, race_grp, mx) |>
  mutate(mx = round(1000 * mx, 1)) |>
  pivot_wider(names_from = race_grp, values_from = mx) |>
  print(n = Inf, width = Inf)

write_csv(alri, out_file)
message("Written: ", out_file)
rm(raw, cases, counts, pop, alri); gc()
