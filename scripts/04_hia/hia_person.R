# =============================================================================
# hia_person.R
# Person-level health impact analysis: baseline burden AND scenario impact.
# Follows prepare_exposure_population.R. Scenario-agnostic: the project, its
# scenarios and its sources come from the prep folder's manifest and the
# project config; nothing project-specific is coded here.
#
# Run as:  Rscript hia_person.R <project> [prep folder]
#          (defaults: port_elec, newest complete prep_* folder)
#
# -----------------------------------------------------------------------------
# One model, two kinds of comparison
# -----------------------------------------------------------------------------
# Every analysis is a comparison (reference -> test) for one pollutant source,
# with Δx_i the change in that source's concentration for person i:
#
#     ΔY     = m × Σ_i (1 − exp(−β × Δx_i))        change in cases, test − reference
#     B_ref  = m × Σ_i (1 − exp(−β × x_ref,i))     burden attributable to the
#                                                  source under the reference
#     pct_change_attrib = 100 × ΣΔY / ΣB_ref       (ratio of sums, per draw)
#     pct_of_cases      = 100 × ΣΔY / Σ(m × P)     (= PAF for a burden analysis)
#
# B_ref equals the burden analysis of the reference scenario. The burden of
# any scenario is obtained directly as a "counterfactual -> scenario" comparison.
#
# where the sums run over the persons of a population cell (analysis geography
# × age × strata) and m is the cell's baseline rate.
#
#   Scenario impact  reference = a scenario, test = a scenario
#                    x_ref = reference concentration, Δx = test − reference
#   Baseline burden  reference = "counterfactual", test = a scenario
#                    x_ref = 0 (so B_ref = 0), Δx = max(test − counterfactual, 0)
#                    ΔY = the burden attributable to the test scenario's
#                    concentrations: y_attr = m × Σ_i (1 − exp(−β × x_excess,i))
#
# Sign convention: ΔY < 0 means fewer cases under the test (a benefit).
#
# The attributable fraction is evaluated for every person and then summed;
# it is never evaluated at a cell-average exposure.
#
# Computation: persons in the same population cell with the same (x_ref, Δx)
# contribute identically, so each distinct row is evaluated once and weighted
# by its person count. Exact — no approximation.
#
# Monte Carlo:
#   - β ~ Normal on the log-RR scale, ONE draw per simulation shared by all
#     persons. Draws with β ≤ 0 are kept.
#   - Baseline rates ~ lognormal, ONE draw per simulation per rate draw group
#     (rate_geoid × age × strata; race fallback shares the "Total" draw;
#     imputed copies of one rate share one draw — see share_imputed_draws).
#   - B_ref and ΔY use the SAME draws in each simulation (paired).
#   - Seeds depend only on run × pollutant (run_seed()), never on the
#     comparison or source, so every comparison uses the same draws. Hence
#     the burden of scenario S equals attrib_ref of any "S -> X" impact
#     comparison (checked in section J when the counterfactuals are 0).
#   - Every summary is a sum WITHIN each draw, followed by percentiles across
#     draws. Ratios are taken per draw after summing (ratio of sums).
#
# "run" = one health outcome specification (run_specs: outcome, baseline-rate
# source, rate geography, age lookup, strata, q_flags).
#
# Inputs
#   config.R                      analysis geography, GEOID helpers, load_project()
#   config/projects/<project>.R   comparisons, hia_sources, pollutant names
#   <processed>/<project>/prep_<timestamp>/   from prepare_exposure_population.R
#     population.parquet, exposure/<scenario>/<source>.parquet, manifest.csv
#     A block-level prep serves tract, block-group and block analyses: the
#     analysis geoid is the first 11 / 12 / 15 characters of the block GEOID
#     (analysis_geo in config.R). A tract-level prep serves tract only.
#
# Outputs: <results>/<project>/hia_<analysis_geo>_<timestamp>/
#   <reference>_vs_<test>/<source>/
#     totals, totals_wide, by_age, by_geo (analysis geography), by_tract
#     (block-group and block only), by_rate_geo, by_county, by_race, by_sex,
#     cells_long (not for blocks)                                   (.csv)
#   totals_all.csv     every comparison x source x run x pollutant
#   hia_config.rds     settings, prep folder, comparisons run
# =============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

script_name   <- "hia"
hia_timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

# ---- A1. Project and prep folder ---------------------------------------------
args     <- commandArgs(trailingOnly = TRUE)
project  <- if (length(args) >= 1) args[1] else "port_elec"
prep_dir <- if (length(args) >= 2) args[2] else NULL   # e.g. "prep_20261130_124700"; NULL = newest
cfg      <- load_project(project)

pollutants <- names(cfg$pollutant_cols)   # exposure column names, e.g. PM25, NO2, BC
cf_name    <- "counterfactual"            # reference name for a baseline burden analysis

# ---- A2. Pollutants: RR table key and counterfactual -------------------------
# rr_keys: pollutant -> exposure name in rr_table. Kept as "TotalPM25" so seeds
# (and results) match earlier runs of the pipeline.
rr_keys         <- c(PM25 = "TotalPM25", NO2 = "NO2", BC = "BC")
counterfactuals <- c(PM25 = 0, NO2 = 0, BC = 0)   # burden analyses only

if (length(setdiff(pollutants, names(rr_keys))) > 0)
  stop("No rr_keys entry for pollutant(s): ", paste(setdiff(pollutants, names(rr_keys)), collapse = ", "))
if (length(setdiff(pollutants, names(counterfactuals))) > 0)
  stop("No counterfactual for pollutant(s): ",
       paste(setdiff(pollutants, names(counterfactuals)), collapse = ", "))

# ---- A3. Monte Carlo ----------------------------------------------------------
seed  <- 2024L
n_sim <- 1000L

# Seed from run and RR key only, never the comparison or source
run_seed <- function(run_id, rr_key) {
  codes <- utf8ToInt(paste(run_id, rr_key))
  seed + sum(codes * seq_along(codes))
}

# Exposure rows per Monte Carlo chunk. Each chunk holds chunk_rows × n_sim
# matrices (~5 million values each).
chunk_rows  <- max(250L, as.integer(5e6 %/% n_sim))
write_cells <- analysis_geo != "block"   # block-level cell file has millions of rows

# Shared draws for imputed baseline rates. Rate cells whose q_flag is in
# imputed_flags and that have identical rate values within the same state and
# age × strata group are copies of ONE imputed rate and share one draw. An
# `imputed_from` column in all_outcomes (geoid of the copied rate) is used
# instead when present.
share_imputed_draws <- TRUE
imputed_flags       <- 1L

# ---- A4. Baseline outcomes ----------------------------------------------------
# Combined baseline outcomes from combine_baseline_outcomes.R (path in config.R)
if (!file.exists(baseline_outcomes_file))
  stop("Baseline outcomes not found: ", baseline_outcomes_file, "\n  Run combine_baseline_outcomes.R.")
all_outcomes <- read_csv(baseline_outcomes_file,
                         col_types = cols(geoid = col_character(), year = col_character(),
                                          q_flag = col_integer(), .default = col_guess()),
                         show_col_types = FALSE)

if (requireNamespace("matrixStats", quietly = TRUE)) {
  row_q <- function(m, probs) matrix(matrixStats::rowQuantiles(m, probs = probs, na.rm = TRUE),
                                     ncol = length(probs))
} else {
  message("Tip: install.packages('matrixStats') to speed up quantile calculations.")
  row_q <- function(m, probs) matrix(t(apply(m, 1, quantile, probs, na.rm = TRUE, names = FALSE)),
                                     ncol = length(probs))
}
row_q3 <- function(m) row_q(m, c(0.025, 0.5, 0.975))

# =============================================================================
# B. Age lookup tables
# =============================================================================

age_lookups <- list(
  "USALEEP" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age == 0 ~ "<1 year", age <= 4 ~ "1 to 4", age <= 14 ~ "5 to 14",
    age <= 24 ~ "15 to 24", age <= 34 ~ "25 to 34", age <= 44 ~ "35 to 44",
    age <= 54 ~ "45 to 54", age <= 64 ~ "55 to 64", age <= 74 ~ "65 to 74",
    age <= 84 ~ "75 to 84", TRUE ~ "85 to 99")),

  "IHME" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age == 0 ~ "<1 year", age <= 4 ~ "1 to 4", age <= 9 ~ "5 to 9",
    age <= 14 ~ "10 to 14", age <= 19 ~ "15 to 19", age <= 24 ~ "20 to 24",
    age <= 29 ~ "25 to 29", age <= 34 ~ "30 to 34", age <= 39 ~ "35 to 39",
    age <= 44 ~ "40 to 44", age <= 49 ~ "45 to 49", age <= 54 ~ "50 to 54",
    age <= 59 ~ "55 to 59", age <= 64 ~ "60 to 64", age <= 69 ~ "65 to 69",
    age <= 74 ~ "70 to 74", age <= 79 ~ "75 to 79", age <= 84 ~ "80 to 84",
    TRUE ~ "85 plus")),

  # GBD asthma incidence, children 0-17 (15 to 19 band applied to ages 15-17)
  "IHMEGBDc" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age == 0      ~ "<1 year",
    age == 1      ~ "12 to 23 months",
    age %in% 2:4  ~ "2 to 4",
    age <= 9      ~ "5 to 9",
    age <= 14     ~ "10 to 14",
    age <= 17     ~ "15 to 19",
    TRUE          ~ NA_character_)),

  # GBD asthma incidence, adults 18+ (15 to 19 band applied to ages 18-19)
  "IHMEGBDa" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age < 18  ~ NA_character_,
    age <= 19 ~ "15 to 19",
    age >= 95 ~ "95 plus",
    TRUE      ~ paste(age %/% 5 * 5, "to", age %/% 5 * 5 + 4))),

  "CDC Wonder" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age < 1 ~ "< 1", age <= 4 ~ "1 to 4", age <= 14 ~ "5 to 14",
    age <= 24 ~ "15 to 24", age <= 34 ~ "25 to 34", age <= 44 ~ "35 to 44",
    age <= 54 ~ "45 to 54", age <= 64 ~ "55 to 64", age <= 74 ~ "65 to 74",
    age <= 84 ~ "75 to 84", TRUE ~ "85 plus")),

  "CDC Places" = tibble(age = 0:99) %>%
    mutate(age_grp = if_else(age >= 18, "18 plus", NA_character_)),

  "CHIS_granular" = tibble(age = 0:99) %>% mutate(age_grp = case_when(
    age <= 4 ~ "0 to 4", age <= 17 ~ "5 to 17",
    age <= 64 ~ "18 to 64", TRUE ~ "65 plus")),

  "CHIS_adult_aggregate" = tibble(age = 0:99) %>%
    mutate(age_grp = if_else(age >= 18, "18 plus", NA_character_)),

  "CHIS_child_aggregate" = tibble(age = 0:99) %>%
    mutate(age_grp = if_else(age <= 17, "0 to 17", NA_character_)),

  "HCAi" = tibble(age = 0:99) %>%
    mutate(age_grp = if_else(age <= 17, "0 to 17", NA_character_))
)

# =============================================================================
# C. Risk ratios
# =============================================================================

rr_table <- tribble(
  ~exposure,   ~otcm_nm,                                        ~rr_central, ~rr_lower, ~rr_upper, ~increment,
  "NO2",       "All-cause mortality",                                  1.04,      1.01,      1.06,        10,
  "BC",        "All-cause mortality",                                  1.02,      1.00,      1.04,         1,
  "TotalPM25", "All-cause mortality",                                  1.03,      1.01,      1.05,         5,
  "NO2",       "Ischemic heart disease mortality",                     1.05,      1.03,      1.08,        10,
  "BC",        "Ischemic heart disease mortality",                     1.05,      0.99,      1.11,         1,
  "TotalPM25", "Ischemic heart disease mortality",                     1.07,      1.04,      1.10,         5,
  "NO2",       "Lung cancer mortality",                                1.04,      1.01,      1.07,        10,
  "BC",        "Lung cancer mortality",                                1.02,      0.88,      1.19,         1,
  "TotalPM25", "Lung cancer mortality",                                1.06,      0.99,      1.13,         5,
  "NO2",       "Current asthma prevalence (children)",                 1.12,      1.02,      1.23,        10, # active asthma RR
  "BC",        "Current asthma prevalence (children)",                 1.25,      0.98,      1.59,         1, # active asthma RR
  "NO2",       "Asthma incidence (children)",                          1.05,      0.99,      1.12,        10, # asthma onset RR
  "BC",        "Asthma incidence (children)",                          1.11,      0.94,      1.31,         1, # asthma onset RR
  "TotalPM25", "Asthma incidence (children)",                          1.33,      0.90,      1.98,         5, # asthma onset RR
  "NO2",       "Asthma incidence (adults)",                            1.10,      1.01,      1.21,        10, # adult asthma onset RR
  "NO2",       "Acute lower respiratory infection (children)",         1.09,      1.03,      1.16,        10,
  "BC",        "Acute lower respiratory infection (children)",         1.30,      0.78,      2.18,         1
) %>%
  mutate(
    beta_central = log(rr_central) / increment,
    beta_lower   = log(rr_lower)   / increment,
    beta_upper   = log(rr_upper)   / increment
  )

# =============================================================================
# C2. Minimum age for adult-derived RRs
# =============================================================================

outcome_min_age <- c(
  "All-cause mortality"              = 15L,
  "Ischemic heart disease mortality" = 15L,
  "Lung cancer mortality"            = 15L
)

apply_min_age <- function(pop, otcm, age_lkp, tag) {
  min_age <- unname(outcome_min_age[otcm])
  if (is.na(min_age)) return(pop)

  split_bins <- age_lkp %>%
    filter(!is.na(age_grp)) %>%
    group_by(age_grp) %>%
    summarise(lo = min(age), hi = max(age), .groups = "drop") %>%
    filter(lo < min_age, hi >= min_age)

  if (nrow(split_bins) > 0) {
    message(sprintf("%s Min age %d splits bin(s) %s; bin-wide rate applied to ages %d+ only.",
                    tag, min_age, paste(split_bins$age_grp, collapse = ", "), min_age))
  }

  n_before <- nrow(pop)
  pop      <- filter(pop, age >= min_age)
  message(sprintf("%s Restricted to ages %d+ (adult RR): %s persons excluded.",
                  tag, min_age, format(n_before - nrow(pop), big.mark = ",")))
  pop
}

# =============================================================================
# D. Run specifications (one health outcome definition per run)
#
# rate_source: baseline-rate data source (the `source` column of all_outcomes).
# q_flags: q_flag values of the baseline-rate cells used in the run
# (0 reliable, 1 suppressed/imputed, 2 unstable, 3 no estimate).
# =============================================================================

run_specs <- tribble(
  ~run_id,    ~otcm_nm,                                       ~rate_source, ~geolevl, ~age_lookup_key,         ~strata,            ~q_flags,  ~label,
  "run_01",   "All-cause mortality",                          "USALEEP",    "tract",  "USALEEP",               list(character(0)), list(0L),  "All-cause mortality | USALEEP | tract | age",
  "run_02",   "All-cause mortality",                          "IHME",       "county", "IHME",                  list(character(0)), list(0L),  "All-cause mortality | IHME | county | age",
  "run_11s2", "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_child_aggregate",  list(character(0)), list(0:2), "Child asthma | CHIS | county | 0-17 | incl. imputed + unstable",
  "run_14s",  "Ischemic heart disease mortality",             "CDC Wonder", "county", "CDC Wonder",            list(character(0)), list(0:2), "IHD | CDC Wonder | county | age | incl. imputed + unstable",
  "run_18",   "Lung cancer mortality",                        "IHME",       "county", "IHME",                  list(character(0)), list(0L),  "Lung cancer | IHME | county | age",
  "run_22",   "Acute lower respiratory infection (children)", "HCAi",       "county", "HCAi",                  list(character(0)), list(0L),  "ALRI | HCAi | county | 0-17",
  "run_24",   "Asthma incidence (children)",                  "IHMEGBD",    "state",  "IHMEGBDc",              list(character(0)), list(0L),  "Child asthma incidence | IHMEGBD | state | age",
  "run_25",   "Asthma incidence (adults)",                    "IHMEGBD",    "state",  "IHMEGBDa",              list(character(0)), list(0L),  "Adult asthma incidence | IHMEGBD | state | age"
  # Other runs with different strata (e.g. list("race_grp"), list("sex_grp")) may be added.
) %>%
  mutate(strata  = map(strata,  ~ .x[[1]]),
         q_flags = map(q_flags, ~ as.integer(.x[[1]])))

stopifnot("Every run needs at least one q_flag" = all(lengths(run_specs$q_flags) > 0),
          "run_id values must be unique"         = !anyDuplicated(run_specs$run_id))

# =============================================================================
# E. Core function — person-level change in attributable cases
# =============================================================================

# Monte Carlo draw group for each baseline-rate cell. Cells with the same key
# share one standard-normal draw per simulation.
make_draw_keys <- function(rates) {
  key <- rates$rate_key
  strata_part <- sub("^[^|]*\\|", "", rates$rate_key)   # strip the geography
  state       <- str_sub(rates$rate_geoid, 1, 2)

  has_src <- rep(FALSE, nrow(rates))
  if ("imputed_from" %in% names(rates)) {
    has_src <- !is.na(rates$imputed_from) & rates$imputed_from != ""
    key[has_src] <- paste("from", rates$imputed_from[has_src], strata_part[has_src], sep = "|")
  }

  if (share_imputed_draws) {
    imp <- !has_src & rates$q_flag %in% imputed_flags
    fmt <- function(v) formatC(v, digits = 12, format = "g")
    key[imp] <- paste("imp", state[imp], strata_part[imp],
                      fmt(rates$mx[imp]), fmt(rates$mx_lower[imp]), fmt(rates$mx_upper[imp]),
                      sep = "|")
  }
  key
}

# Summaries from summed draw matrices (rows = groups, cols = draws).
# Ratios are taken per draw AFTER summing over the group (ratio of sums).
summ_mat <- function(y_m, t_m, ar_m, P_g, ypt_g, arpt_g, dx_g) {
  pct_m <- ifelse(t_m  >  0, 100 * y_m / t_m,  NA_real_)   # % of all baseline cases
  # ar_m != 0 (not > 0): draws with β < 0 give B_ref < 0 and are still valid.
  # Burden analyses have B_ref = 0, so pct_change_attrib is NA there.
  pa_m  <- ifelse(ar_m != 0, 100 * y_m / ar_m, NA_real_)
  yq  <- row_q3(y_m)
  yiq <- row_q(y_m, c(0.25, 0.75))
  pq  <- row_q3(pct_m)
  paq <- row_q3(pa_m)
  arq <- row_q3(ar_m)
  tibble(
    P                       = P_g,
    delta_x_mean            = dx_g,          # population-weighted mean Δx
    y_central_pt            = ypt_g,         # ΔY point estimate (central β and rates)
    y_central               = yq[, 2],       # ΔY, Monte Carlo median
    y_lower                 = yq[, 1],
    y_upper                 = yq[, 3],
    y_p25                   = yiq[, 1],
    y_p75                   = yiq[, 2],
    rate_per_100k           = 1e5 * yq[, 2] / P_g,
    rate_per_100k_low       = 1e5 * yq[, 1] / P_g,
    rate_per_100k_high      = 1e5 * yq[, 3] / P_g,
    rate_per_100k_p25       = 1e5 * yiq[, 1] / P_g,
    rate_per_100k_p75       = 1e5 * yiq[, 2] / P_g,
    prob_increase           = rowMeans(y_m > 0),
    prob_decrease           = rowMeans(y_m < 0),
    pct_of_cases            = pq[, 2],       # = PAF (%) for a burden analysis
    pct_of_cases_lower      = pq[, 1],
    pct_of_cases_upper      = pq[, 3],
    attrib_ref_pt           = arpt_g,        # B_ref point estimate
    attrib_ref              = arq[, 2],
    attrib_ref_lower        = arq[, 1],
    attrib_ref_upper        = arq[, 3],
    pct_change_attrib       = paq[, 2],      # median of per-draw ratios
    pct_change_attrib_lower = paq[, 1],
    pct_change_attrib_upper = paq[, 3],
    pct_change_attrib_pt    = ifelse(arpt_g != 0, 100 * ypt_g / arpt_g, NA_real_)  # ratio of point estimates
  )
}

run_hia_person <- function(merged_data, run_row, rr_row, pollutant, comp_meta, is_burden,
                           n_sim, chunk_rows = 5000L) {

  base_col  <- paste0("base",  pollutant)
  delta_col <- paste0("delta", pollutant)

  run_id      <- as.character(run_row$run_id)
  otcm        <- as.character(run_row$otcm_nm)
  rate_src    <- as.character(run_row$rate_source)
  geolvl      <- as.character(run_row$geolevl)
  age_lkp_key <- as.character(run_row$age_lookup_key)
  q_keep      <- as.integer(unlist(run_row$q_flags))
  label       <- as.character(run_row$label)
  strata      <- as.character(unlist(run_row$strata))
  strata      <- strata[!is.na(strata)]
  tag         <- sprintf("[%s | %s]", run_id, pollutant)

  # --- E1. Outcome rows ------------------------------------------------------
  outcome <- all_outcomes %>%
    filter(otcm_nm == otcm, source == rate_src, geolevl == geolvl,
           q_flag %in% q_keep, age_grp != "All ages")

  if (nrow(outcome) == 0) {
    message(tag, " No outcome data — skipping.")
    return(NULL)
  }

  # --- E2. Active strata + aggregate-row filter ------------------------------
  active_strata <- strata[vapply(strata, function(s)
    s %in% names(outcome) && n_distinct(outcome[[s]]) > 1, logical(1))]

  strata_used <- paste(c("Age", c(sex_grp = "Sex", race_grp = "Race")[active_strata]),
                       collapse = " + ")

  rate_keys  <- c("rate_geoid", "age_grp", active_strata)   # baseline-rate cell
  group_cols <- c("geoid", rate_keys)                       # population cell

  if (!"sex_grp"  %in% active_strata) outcome <- filter(outcome, sex_grp  == "Both")
  if (!"race_grp" %in% active_strata) outcome <- filter(outcome, race_grp == "Total")

  if (nrow(outcome) == 0) {
    message(tag, " No outcome rows after aggregate-row filter — skipping.")
    return(NULL)
  }

  # --- E3. Persons -----------------------------------------------------------
  pop <- merged_data %>%
    inner_join(age_lookups[[age_lkp_key]], by = "age") %>%
    filter(!is.na(age_grp), !is.na(.data[[base_col]]), !is.na(.data[[delta_col]])) %>%
    mutate(x_base  = .data[[base_col]],    # reference concentration (0 for burden)
           x_delta = .data[[delta_col]])   # Δx

  pop <- apply_min_age(pop, otcm, age_lookups[[age_lkp_key]], tag)

  n_chars <- switch(geolvl, tract = 11L, county = 5L, state = 2L,
                    stop(tag, " Unknown geolevl: ", geolvl))
  pop <- mutate(pop, rate_geoid = str_sub(geoid, 1, n_chars))

  if ("sex_grp"  %in% active_strata && !"sex_grp"  %in% names(pop)) pop <- rename(pop, sex_grp  = sex)
  if ("race_grp" %in% active_strata && !"race_grp" %in% names(pop)) pop <- rename(pop, race_grp = race)

  if (nrow(pop) == 0) {
    message(tag, " No persons matched age lookup — skipping.")
    return(NULL)
  }

  if (!is_burden) {
    n_neg <- sum(pop$x_base < 0)
    if (n_neg > 0) warning(sprintf("%s %s persons have a negative reference concentration.",
                                   tag, format(n_neg, big.mark = ",")))
  }

  # --- E3b. Distinct (cell, x_ref, Δx) rows ----------------------------------
  n_persons <- nrow(pop)
  exp_rows <- pop %>%
    group_by(across(all_of(c(group_cols, "x_base", "x_delta")))) %>%
    summarise(n = n(), .groups = "drop")
  rm(pop)

  message(sprintf("%s %s persons -> %s distinct cell × exposure rows (%.1f%%).",
                  tag, format(n_persons, big.mark = ","),
                  format(nrow(exp_rows), big.mark = ","),
                  100 * nrow(exp_rows) / n_persons))

  pop_cells <- exp_rows %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      P       = sum(n),
      x_base  = sum(n * x_base)  / sum(n),            # cell means, for reporting only
      x_delta = sum(n * x_delta) / sum(n),
      .groups = "drop"
    )

  # --- E4. Join baseline rates on rate_geoid --------------------------------
  rate_cols <- c("mx", "mx_lower", "mx_upper", "q_flag", "outcome_year",
                 intersect("imputed_from", names(outcome)))
  outcome_slim <- outcome %>%
    rename(rate_geoid = geoid, outcome_year = year) %>%
    select(all_of(c(rate_keys, rate_cols)))

  n_dup <- outcome_slim %>% dplyr::count(across(all_of(rate_keys))) %>% filter(n > 1) %>% nrow()
  if (n_dup > 0) warning(sprintf("%s %d duplicated rate keys — join will fan out.", tag, n_dup))

  pop_cells <- left_join(pop_cells, outcome_slim, by = rate_keys) %>%
    mutate(rate_fallback = FALSE)

  # --- E4b. Race fallback: unmatched race → "Total" rate --------------------
  fb_cols <- setdiff(rate_keys, "race_grp")

  if ("race_grp" %in% active_strata && anyNA(pop_cells$mx)) {
    unmatched <- is.na(pop_cells$mx)
    message(sprintf("%s %s persons in unmatched race — assigning 'Total' rate.",
                    tag, format(sum(pop_cells$P[unmatched]), big.mark = ",")))

    fallback <- outcome %>%
      filter(race_grp == "Total") %>%
      rename(rate_geoid = geoid, outcome_year = year) %>%
      select(all_of(c(fb_cols, rate_cols)))

    n_dup_fb <- fallback %>% dplyr::count(across(all_of(fb_cols))) %>% filter(n > 1) %>% nrow()
    if (n_dup_fb > 0) warning(sprintf("%s %d duplicated fallback keys.", tag, n_dup_fb))

    filled <- pop_cells[unmatched, ] %>%
      select(-all_of(rate_cols)) %>%
      left_join(fallback, by = fb_cols) %>%
      mutate(rate_fallback = TRUE)

    pop_cells <- bind_rows(pop_cells[!unmatched, ], filled)
  }

  # --- E4c. Drop cells with no baseline rate --------------------------------
  P_before  <- sum(pop_cells$P)
  pop_cells <- filter(pop_cells, !is.na(mx))
  P_excl    <- P_before - sum(pop_cells$P)

  if (P_excl > 0) {
    message(sprintf("%s %s persons (%.1f%%) dropped — no matching baseline rate.",
                    tag, format(P_excl, big.mark = ","), 100 * P_excl / P_before))
  }
  if (nrow(pop_cells) == 0) return(NULL)

  main_key <- do.call(paste, c(pop_cells[rate_keys], sep = "|"))
  fb_key   <- paste(do.call(paste, c(pop_cells[fb_cols], sep = "|")), "Total", sep = "|")
  pop_cells$rate_key <- ifelse(pop_cells$rate_fallback, fb_key, main_key)
  pop_cells$tract    <- str_sub(pop_cells$geoid, 1, 11)
  pop_cells$county   <- str_sub(pop_cells$geoid, 1, 5)

  # --- E4d. Link exposure rows to cells; order rows by cell ------------------
  pop_cells <- arrange(pop_cells, geoid)       # each geoid occupies consecutive cells
  n_cells   <- nrow(pop_cells)
  pop_cells$cell_id <- seq_len(n_cells)

  exp_rows <- exp_rows %>%
    inner_join(select(pop_cells, all_of(group_cols), cell_id), by = group_cols) %>%
    select(cell_id, x_base, x_delta, n) %>%
    arrange(cell_id)

  rows_per_cell <- tabulate(exp_rows$cell_id, nbins = n_cells)
  stopifnot("Every cell needs at least one exposure row" = all(rows_per_cell > 0),
            "Persons lost linking exposure rows to cells"  = sum(exp_rows$n) == sum(pop_cells$P))

  # Person-level point estimates (central β, central rate): Σ_i AF_i per cell
  b0      <- rr_row$beta_central
  S_ref_c <- as.numeric(rowsum(exp_rows$n * (1 - exp(-b0 * exp_rows$x_base)),  exp_rows$cell_id))
  S_dy_c  <- as.numeric(rowsum(exp_rows$n * (1 - exp(-b0 * exp_rows$x_delta)), exp_rows$cell_id))
  y_pt_cell  <- pop_cells$mx * S_dy_c     # ΔY point estimate per cell
  ar_pt_cell <- pop_cells$mx * S_ref_c    # B_ref point estimate per cell (0 for burden)

  # --- E5. Monte Carlo: shared, paired draws ---------------------------------
  # RNG order: β first, then rate z-draws
  set.seed(run_seed(run_id, rr_row$exposure))
  se_beta    <- (rr_row$beta_upper - rr_row$beta_lower) / (2 * 1.96)
  beta_draws <- rnorm(n_sim, rr_row$beta_central, se_beta)

  if (any(beta_draws <= 0)) {
    message(sprintf("%s %.1f%% of beta draws are <= 0 (RR lower bound near/below 1); kept.",
                    tag, 100 * mean(beta_draws <= 0)))
  }

  rate_idx <- match(pop_cells$rate_key, unique(pop_cells$rate_key))
  rates    <- pop_cells[!duplicated(pop_cells$rate_key), ]   # same order as unique()
  n_rates  <- nrow(rates)

  has_ci <- with(rates, !is.na(mx_lower) & !is.na(mx_upper) &
                   mx > 0 & mx_lower > 0 & mx_upper > 0)
  if (any(!has_ci)) {
    message(sprintf("%s %d of %d baseline-rate cells have no CI — RR uncertainty only.",
                    tag, sum(!has_ci), n_rates))
  }

  log_mean <- ifelse(rates$mx > 0, log(rates$mx), 0)
  log_sd   <- ifelse(has_ci, (log(rates$mx_upper) - log(rates$mx_lower)) / (2 * 1.96), 0)

  draw_key <- make_draw_keys(rates)
  dk_idx   <- match(draw_key, unique(draw_key))
  n_dk     <- max(dk_idx)
  if (n_dk < n_rates) {
    message(sprintf("%s %d imputed baseline-rate cells share %d draw group(s).",
                    tag, sum(duplicated(draw_key) | duplicated(draw_key, fromLast = TRUE)),
                    sum(table(draw_key) > 1)))
  }
  z_draws    <- matrix(rnorm(n_dk * n_sim), nrow = n_dk, ncol = n_sim)
  rate_draws <- exp(log_mean + log_sd * z_draws[dk_idx, , drop = FALSE])   # n_rates × n_sim
  rate_draws[rates$mx == 0, ] <- 0

  group_vars <- intersect(c("age_grp", "geoid", "tract", "county", "rate_geoid", "race_grp", "sex_grp"),
                          names(pop_cells))
  if (analysis_geo == "tract") group_vars <- setdiff(group_vars, "tract")   # tract = geoid
  if (geolvl == "tract")       group_vars <- setdiff(group_vars, "rate_geoid")
  group_vars <- group_vars[vapply(group_vars, function(v) n_distinct(pop_cells[[v]]) >= 2,
                                  logical(1))]

  # The analysis geography (geoid) is summarised chunk by chunk ("streamed");
  # every other grouping is accumulated across chunks.
  stream_geo <- "geoid" %in% group_vars
  acc_vars   <- setdiff(group_vars, "geoid")

  levels_list <- set_names(lapply(acc_vars, function(v) sort(unique(pop_cells[[v]]))), acc_vars)
  acc_y   <- lapply(levels_list, function(l) matrix(0, length(l), n_sim, dimnames = list(l, NULL)))
  acc_tot <- acc_y      # all baseline cases, m × P
  acc_ar  <- acc_y      # B_ref
  sum_y   <- numeric(n_sim)
  sum_tot <- numeric(n_sim)
  sum_ar  <- numeric(n_sim)
  cell_q  <- matrix(NA_real_, n_cells, 3)
  geo_parts <- list()

  # Point estimates by geoid (needed while streaming)
  P_geo    <- tapply(pop_cells$P,                     pop_cells$geoid, sum)
  ypt_geo  <- tapply(y_pt_cell,                       pop_cells$geoid, sum)
  arpt_geo <- tapply(ar_pt_cell,                      pop_cells$geoid, sum)
  dx_geo   <- tapply(pop_cells$P * pop_cells$x_delta, pop_cells$geoid, sum) / P_geo

  # Chunks of whole geoids (all their cells), about chunk_rows exposure rows each
  row_end    <- cumsum(rows_per_cell)
  row_start  <- row_end - rows_per_cell + 1L
  geo_idx    <- match(pop_cells$geoid, unique(pop_cells$geoid))
  geo_rows   <- as.numeric(rowsum(rows_per_cell, geo_idx))
  geo_start  <- cumsum(geo_rows) - geo_rows
  cell_chunk <- (geo_start %/% chunk_rows)[geo_idx]

  for (ch in split(seq_len(n_cells), cell_chunk)) {
    r   <- row_start[ch[1]]:row_end[ch[length(ch)]]
    cid <- exp_rows$cell_id[r]
    nn  <- exp_rows$n[r]

    # Σ_i n_i × AF_i per cell and draw (exact, person-level), same β per draw
    S_dy <- unname(rowsum(nn * (1 - exp(-outer(exp_rows$x_delta[r], beta_draws))), cid))

    rd    <- rate_draws[rate_idx[ch], , drop = FALSE]
    tot_m <- pop_cells$P[ch] * rd           # all baseline cases
    y_m   <- rd * S_dy                      # ΔY
    if (is_burden) {
      ar_m <- matrix(0, nrow(y_m), n_sim)   # B_ref = 0 at the counterfactual
    } else {
      S_ar <- unname(rowsum(nn * (1 - exp(-outer(exp_rows$x_base[r], beta_draws))), cid))
      ar_m <- rd * S_ar                     # B_ref
      rm(S_ar)
    }
    rm(S_dy)

    cell_q[ch, ] <- row_q3(y_m)
    sum_y   <- sum_y   + colSums(y_m)
    sum_tot <- sum_tot + colSums(tot_m)
    sum_ar  <- sum_ar  + colSums(ar_m)

    for (v in acc_vars) {
      g  <- pop_cells[[v]][ch]
      ry <- rowsum(y_m,   g)
      rt <- rowsum(tot_m, g)
      ra <- rowsum(ar_m,  g)
      lv <- rownames(ry)
      acc_y[[v]][lv, ]   <- acc_y[[v]][lv, , drop = FALSE]   + ry
      acc_tot[[v]][lv, ] <- acc_tot[[v]][lv, , drop = FALSE] + rt
      acc_ar[[v]][lv, ]  <- acc_ar[[v]][lv, , drop = FALSE]  + ra
    }

    # Every geoid in this chunk is complete here, so summarise it now
    if (stream_geo) {
      g  <- pop_cells$geoid[ch]
      ry <- rowsum(y_m,   g)
      rt <- rowsum(tot_m, g)
      ra <- rowsum(ar_m,  g)
      lv <- rownames(ry)
      geo_parts[[length(geo_parts) + 1L]] <-
        bind_cols(tibble(geoid = lv),
                  summ_mat(ry, rt[lv, , drop = FALSE], ra[lv, , drop = FALSE],
                           as.numeric(P_geo[lv]), as.numeric(ypt_geo[lv]),
                           as.numeric(arpt_geo[lv]), as.numeric(dx_geo[lv])))
    }
  }

  # --- E6. Outputs -----------------------------------------------------------
  meta <- bind_cols(
    comp_meta,
    tibble(
      run_id         = run_id,
      run_label      = label,
      otcm_nm        = otcm,
      rate_source    = rate_src,       # baseline-rate data source
      geolevl        = geolvl,         # geography of the baseline rate
      strata_used    = strata_used,
      pollutant      = pollutant,
      rr_key         = rr_row$exposure,
      counterfactual = if (is_burden) unname(counterfactuals[[pollutant]]) else NA_real_,
      q_flags        = paste(q_keep, collapse = ","),
      n_sim          = n_sim,
      analysis_geo   = analysis_geo
    )
  )

  y_tot_cell <- pop_cells$mx * pop_cells$P   # all baseline cases per cell

  cells <- NULL
  if (write_cells) {
    cells <- pop_cells %>%
      select(-rate_key, -cell_id) %>%
      mutate(
        y_total_central    = y_tot_cell,                   # all baseline cases
        af_ref_central     = S_ref_c / P,                  # person-averaged AF, reference
        af_delta_central   = S_dy_c / P,                   # person-averaged AF of Δx
        attrib_ref_pt      = ar_pt_cell,                   # B_ref (person-level)
        y_central          = y_pt_cell,                    # ΔY point estimate (person-level)
        y_lower            = cell_q[, 1],
        y_upper            = cell_q[, 3]
      ) %>%
      bind_cols(meta[rep(1, n_cells), ], .)
  }

  group_ui <- function(v) {
    if (!v %in% group_vars) return(NULL)
    if (v == "geoid") {
      g <- bind_rows(geo_parts) %>% arrange(geoid)
      return(bind_cols(meta[rep(1, nrow(g)), ], g))
    }
    lv     <- levels_list[[v]]
    key    <- pop_cells[[v]]
    P_g    <- as.numeric(tapply(pop_cells$P,                     key, sum)[lv])
    ypt_g  <- as.numeric(tapply(y_pt_cell,                       key, sum)[lv])
    arpt_g <- as.numeric(tapply(ar_pt_cell,                      key, sum)[lv])
    dx_g   <- as.numeric(tapply(pop_cells$P * pop_cells$x_delta, key, sum)[lv]) / P_g
    bind_cols(
      meta[rep(1, length(lv)), ],
      tibble(!!v := lv),
      summ_mat(acc_y[[v]][lv, , drop = FALSE],  acc_tot[[v]][lv, , drop = FALSE],
               acc_ar[[v]][lv, , drop = FALSE],
               P_g, ypt_g, arpt_g, dx_g)
    )
  }

  y_pt  <- sum(y_pt_cell)
  ar_pt <- sum(ar_pt_cell)

  total_ui <- bind_cols(
    meta,
    summ_mat(matrix(sum_y,  nrow = 1), matrix(sum_tot, nrow = 1),
             matrix(sum_ar, nrow = 1),
             sum(pop_cells$P), y_pt, ar_pt,
             sum(pop_cells$P * pop_cells$x_delta) / sum(pop_cells$P)),
    pct_pop_excluded = 100 * P_excl / P_before
  )

  message(sprintf("%s ΔY point estimate: %.3f | median %.3f (%.3f, %.3f).",
                  tag, y_pt, total_ui$y_central, total_ui$y_lower, total_ui$y_upper))

  list(
    cells       = cells,
    total_ui    = total_ui,
    age_ui      = group_ui("age_grp"),
    geo_ui      = group_ui("geoid"),        # analysis geography (tract, block group or block)
    tract_ui    = group_ui("tract"),        # block-group and block analyses only
    county_ui   = group_ui("county"),
    rate_geo_ui = group_ui("rate_geoid"),
    race_ui     = group_ui("race_grp"),
    sex_ui      = group_ui("sex_grp")
  )
}

# =============================================================================
# F. Loading (from the prep folder)
# =============================================================================

# Prep folder: the one named, or the newest complete prep_* folder
find_prep_dir <- function(prep_dir) {
  root <- cfg$paths$processed
  if (is.null(prep_dir)) {
    d <- list.dirs(root, recursive = FALSE)
    d <- d[grepl("^prep_\\d{8}_\\d{6}$", basename(d)) &
             file.exists(file.path(d, "manifest.csv"))]
    if (length(d) == 0) stop("No complete prep folder (with manifest.csv) in ", root)
    d <- tail(sort(d), 1)
  } else {
    d <- if (dir.exists(prep_dir)) prep_dir else file.path(root, prep_dir)
  }
  for (f in c("manifest.csv", "population.parquet", "population_qa.csv"))
    if (!file.exists(file.path(d, f))) stop(f, " not found in prep folder ", d)
  message("Prep folder: ", d)
  d
}

# Population rows, sorted by ind_id. The prep's geoid is at prep_geo (usually
# block); the analysis geoid is its first analysis_geo_len characters, since
# blocks nest in block groups and tracts. The prep-level geoid is kept in
# `prep_geoids` to check the exposure files.
load_prep_population <- function(prep_dir) {
  qa <- read_csv(file.path(prep_dir, "population_qa.csv"), show_col_types = FALSE)
  prep_geo <- if ("prep_geo" %in% names(qa)) qa$prep_geo else qa$analysis_geo   # older preps
  if (geoid_nchar[[prep_geo]] < analysis_geo_len)
    stop("Prep folder is at ", prep_geo, " level, coarser than analysis_geo = \"", analysis_geo,
         "\" in config.R. Re-run prepare_exposure_population.R with prep_geo = \"block\".")

  pop <- arrow::read_parquet(file.path(prep_dir, "population.parquet"),
                             col_select = c("ind_id", "geoid", "age", "sex", "race"))
  pop$geoid <- as.character(pop$geoid)
  if (anyDuplicated(pop$ind_id)) stop("Duplicated ind_id values in population.parquet")
  if (any(nchar(pop$geoid) != geoid_nchar[[prep_geo]]))
    stop("Some geoids in population.parquet are not ", prep_geo, " GEOIDs.")

  prep_geoids <<- pop$geoid
  pop$geoid   <- geo_parent(pop$geoid, analysis_geo)
  message(sprintf("Prep geography: %s -> analysis geography: %s", prep_geo, analysis_geo))
  pop
}

# Pollutant columns for one scenario × source, checked against the population rows
read_prep_exposure <- function(src, scenario, pop) {
  file <- manifest$file[manifest$scenario == scenario & manifest$source == src]
  if (length(file) != 1)
    stop(sprintf("Expected one manifest row for source '%s' in scenario '%s', found %d.",
                 src, scenario, length(file)))
  f <- file.path(prep_dir, file)
  if (!file.exists(f)) stop("Exposure file not found: ", f)

  e <- arrow::read_parquet(f, col_select = all_of(c("ind_id", "geoid", pollutants)))
  if (nrow(e) != nrow(pop) || !identical(e$ind_id, pop$ind_id))
    stop(file, ": persons do not match population.parquet.")
  if (!identical(as.character(e$geoid), prep_geoids))
    stop(file, ": geoids do not match population.parquet.")
  e
}

# Population + base<p> (reference concentration) and delta<p> (Δx) per pollutant.
# Burden (reference = counterfactual): base = 0, delta = max(test − cf, 0).
load_comparison <- function(comp_row, pop) {
  tst <- read_prep_exposure(comp_row$source, comp_row$test, pop)
  if (comp_row$analysis == "burden") {
    for (p in pollutants) {
      pop[[paste0("base",  p)]] <- 0
      pop[[paste0("delta", p)]] <- pmax(tst[[p]] - counterfactuals[[p]], 0)
    }
  } else {
    ref <- read_prep_exposure(comp_row$source, comp_row$reference, pop)
    for (p in pollutants) {
      pop[[paste0("base",  p)]] <- ref[[p]]
      pop[[paste0("delta", p)]] <- tst[[p]] - ref[[p]]
    }
  }
  if (all(vapply(pollutants, function(p) all(pop[[paste0("delta", p)]] == 0, na.rm = TRUE),
                 logical(1))))
    message(sprintf("%s: %s and %s give all-zero Δx.", comp_row$source,
                    comp_row$reference, comp_row$test))
  pop
}

# =============================================================================
# G. Run every run_spec × pollutant for one comparison × source; write outputs
# =============================================================================

write_if <- function(x, path) if (!is.null(x) && nrow(x) > 0) write_csv(x, path)

run_comparison <- function(cmp, comp_row) {

  is_burden <- comp_row$analysis == "burden"
  comp_meta <- tibble(
    analysis   = comp_row$analysis,
    comparison = comp_row$comparison,
    source     = comp_row$source,      # pollutant source (exposure file)
    reference  = comp_row$reference,
    test       = comp_row$test
  )

  message(sprintf("\n################ %s | %s: %s -> %s ################",
                  toupper(comp_row$analysis), comp_row$source,
                  comp_row$reference, comp_row$test))

  results <- list()

  for (i in seq_len(nrow(run_specs))) {
    run_row <- run_specs[i, ]
    message(sprintf("\n=== %s | %s | %s: %s ===", comp_row$comparison, comp_row$source,
                    run_row$run_id, run_row$label))

    for (p in pollutants) {
      rr_row <- rr_table %>% filter(otcm_nm == run_row$otcm_nm, exposure == rr_keys[[p]])
      if (nrow(rr_row) == 0) {
        message(sprintf("  [%s | %s] No RR — skipping.", run_row$run_id, p))
        next
      }

      res <- run_hia_person(
        merged_data = cmp,
        run_row     = run_row,
        rr_row      = rr_row,
        pollutant   = p,
        comp_meta   = comp_meta,
        is_burden   = is_burden,
        n_sim       = n_sim,
        chunk_rows  = chunk_rows
      )
      if (!is.null(res)) results[[paste(run_row$run_id, p, sep = "_")]] <- res
    }
  }

  if (length(results) == 0) {
    message("No results for this comparison.")
    return(NULL)
  }

  totals <- map(results, "total_ui") %>% bind_rows() %>% arrange(otcm_nm, pollutant, run_id)

  # Side-by-side by pollutant — deliberately NOT summed across pollutants
  totals_wide <- totals %>%
    mutate(est = if (is_burden)
      sprintf("%.2f (%.2f, %.2f) | PAF %.2f%%", y_central, y_lower, y_upper, pct_of_cases)
    else
      sprintf("%.2f (%.2f, %.2f) | %+.1f%%", y_central, y_lower, y_upper, pct_change_attrib)) %>%
    select(run_id, run_label, otcm_nm, rr_key, est) %>%
    pivot_wider(names_from = rr_key, values_from = est)

  message(sprintf("\n=== %s | %s: %s, %s -> %s (median, 95%% UI | %s) ===",
                  comp_row$analysis, comp_row$source,
                  if (is_burden) "attributable cases" else "change in attributable cases",
                  comp_row$reference, comp_row$test,
                  if (is_burden) "% of cases" else "% change in attributable burden"))
  print(totals_wide, n = Inf, width = Inf)

  sub_dir <- file.path(out_dir, comp_row$comparison, comp_row$source)
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  out <- function(stem) file.path(sub_dir, paste0(stem, ".csv"))

  if (write_cells) write_if(map(results, "cells") %>% compact() %>% bind_rows(), out("cells_long"))
  write_if(totals,      out("totals"))
  write_if(totals_wide, out("totals_wide"))
  for (g in c("age", "geo", "tract", "county", "rate_geo", "race", "sex"))
    write_if(map(results, paste0(g, "_ui")) %>% compact() %>% bind_rows(), out(paste0("by_", g)))

  message("Outputs written to ", sub_dir)
  totals
}

# =============================================================================
# H. Comparisons to run (project config, checked against the manifest)
# =============================================================================

prep_dir <- find_prep_dir(prep_dir)
manifest <- read_csv(file.path(prep_dir, "manifest.csv"), show_col_types = FALSE)

if (is.null(cfg$comparisons))
  stop("No comparisons in config/projects/", project, ".R (setting `comparisons`).")
comparison_pairs <- as_tibble(cfg$comparisons) %>% mutate(across(everything(), as.character))
if (!all(c("reference", "test") %in% names(comparison_pairs)))
  stop("`comparisons` needs columns reference and test.")

if (cf_name %in% manifest$scenario)
  stop("A scenario is named '", cf_name, "', which is reserved for burden analyses.")
if (any(comparison_pairs$test == cf_name))
  stop("'", cf_name, "' can only be a reference, not a test.")
if (any(comparison_pairs$reference == comparison_pairs$test))
  stop("A comparison has the same reference and test.")
if (anyDuplicated(paste(comparison_pairs$reference, comparison_pairs$test)))
  stop("A comparison is listed twice.")

unknown_sc <- setdiff(c(setdiff(comparison_pairs$reference, cf_name), comparison_pairs$test),
                      manifest$scenario)
if (length(unknown_sc) > 0)
  stop("Scenario(s) not in the prep manifest: ", paste(unknown_sc, collapse = ", "),
       "\n  Scenarios available: ", paste(unique(manifest$scenario), collapse = ", "))

hia_sources <- if (is.null(cfg$hia_sources)) unique(manifest$source) else cfg$hia_sources
unknown_src <- setdiff(hia_sources, manifest$source)
if (length(unknown_src) > 0)
  stop("Source(s) not in the prep manifest: ", paste(unknown_src, collapse = ", "))

has_file <- function(src, sc) paste(sc, src) %in% paste(manifest$scenario, manifest$source)

comparisons <- expand_grid(comparison_pairs, source = hia_sources) %>%
  mutate(
    analysis   = if_else(reference == cf_name, "burden", "impact"),
    comparison = paste0(reference, "_vs_", test),
    available  = (analysis == "burden" | map2_lgl(source, reference, has_file)) &
                 map2_lgl(source, test, has_file)
  )

if (any(!comparisons$available))
  message("Skipped — source missing from a scenario: ",
          paste(comparisons$comparison[!comparisons$available], "/",
                comparisons$source[!comparisons$available], sep = "", collapse = ", "))
comparisons <- filter(comparisons, available) %>% select(-available)
if (nrow(comparisons) == 0) stop("No comparisons to run.")

message("Comparisons to run (Δx = test - reference; burden: test - counterfactual):")
print(comparisons %>% count(analysis, reference, test, name = "n_sources"), n = Inf)

out_dir <- file.path(cfg$paths$results, paste0(script_name, "_", analysis_geo, "_", hia_timestamp))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(project_config = cfg, hia_timestamp = hia_timestamp, prep_dir = prep_dir,
             analysis_geo = analysis_geo, comparisons_run = comparisons, rr_keys = rr_keys,
             counterfactuals = counterfactuals, n_sim = n_sim, seed = seed,
             run_specs = run_specs, rr_table = rr_table),
        file.path(out_dir, "hia_config.rds"))

# =============================================================================
# I. Execute
# =============================================================================

pop <- load_prep_population(prep_dir)
message(sprintf("Population: %s persons | analysis geography: %s (%s units)",
                format(nrow(pop), big.mark = ","), analysis_geo,
                format(n_distinct(pop$geoid), big.mark = ",")))

all_totals <- list()

for (k in seq_len(nrow(comparisons))) {
  comp_row <- comparisons[k, ]
  cmp <- load_comparison(comp_row, pop)
  all_totals[[paste(comp_row$comparison, comp_row$source, sep = "/")]] <- run_comparison(cmp, comp_row)
  rm(cmp); gc()
}

# =============================================================================
# J. Cross-comparison summary and checks
# =============================================================================

summary_all <- bind_rows(all_totals)
write_csv(summary_all, file.path(out_dir, "totals_all.csv"))

message("\n=== Cases by comparison (median, 95% UI): burden = attributable, impact = change ===")
print(
  summary_all %>%
    mutate(est = sprintf("%.2f (%.2f, %.2f)", y_central, y_lower, y_upper)) %>%
    select(source, run_id, otcm_nm, rr_key, comparison, est) %>%
    pivot_wider(names_from = comparison, values_from = est),
  n = Inf, width = Inf
)

# Burden of scenario S should equal attrib_ref of every "S -> X" impact
# comparison (same seeds and draws), when the counterfactuals are all 0.
if (all(counterfactuals == 0) && all(c("burden", "impact") %in% summary_all$analysis)) {
  burden_pts <- summary_all %>% filter(analysis == "burden") %>%
    select(source, scenario = test, run_id, rr_key, burden_pt = y_central_pt)
  impact_pts <- summary_all %>% filter(analysis == "impact") %>%
    select(source, scenario = reference, run_id, rr_key, impact_pt = attrib_ref_pt)
  xc <- inner_join(impact_pts, burden_pts, by = c("source", "scenario", "run_id", "rr_key")) %>%
    mutate(pct_diff = 100 * (impact_pt - burden_pt) / abs(burden_pt))
  if (nrow(xc) > 0) {
    worst <- max(abs(xc$pct_diff), na.rm = TRUE)
    message(sprintf("\nCross-check burden vs impact attrib_ref: %d pairs, max |diff| %.2g%%.",
                    nrow(xc), worst))
    if (worst > 1e-6)
      warning("Burden and impact attrib_ref differ — check which persons are kept (missing ",
              "concentrations in one scenario drop persons from the impact analysis).",
              call. = FALSE)
  }
}

# Identical results for different tests (same reference and source) usually
# mean the same input was used twice
sigs <- summary_all %>%
  arrange(run_id, pollutant) %>%
  group_by(reference, test, source) %>%
  summarise(sig = paste(signif(y_central_pt, 10), collapse = "|"), .groups = "drop")
dup_sig <- sigs %>% group_by(reference, source, sig) %>% filter(n() > 1)
if (nrow(dup_sig) > 0)
  warning("Comparisons with identical results (check input files): ",
          paste(dup_sig$source, ": ", dup_sig$reference, " -> ", dup_sig$test,
                sep = "", collapse = ", "), call. = FALSE)

message(sprintf("\nDone. %d comparison x source sets written to %s", length(all_totals), out_dir))
