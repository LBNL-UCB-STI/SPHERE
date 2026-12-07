# =============================================================================
# check_chis_imputation.R
# Which imputation suits suppressed CHIS child asthma prevalence (ages 0-17):
# the California rate, or the mean of the k nearest counties?
#
# 1. SFBA means: the 9 SFBA county rates with suppressed counties filled by
#    each method; simple and child-weighted means, next to the published-only
#    mean.
# 2. Leave-one-out test: every California county WITH a published estimate is
#    predicted as if it were suppressed, by
#       a. the California rate (same age group)
#       b. the mean of its k nearest counties with a published estimate
#          (centroid distance, as impute_nearest() in clean_asthma_prevalence_CHIS.R)
#    and the errors are compared (mean error = bias, mean absolute error,
#    RMSE). The method with the smaller errors predicts real county rates
#    better. Done for all published counties and for reliable ones only
#    (q_flag 0), since unstable published values are noisy targets.
#
# Run from the repo root:  source("scripts/tools/check_chis_imputation.R")
# =============================================================================

library(dplyr)
library(readr)
library(stringr)

source("config.R")   # load_ca_county_centroids(), ca_county_neighbours(), sfba_fips

# =============================================================================
# A. Settings
# =============================================================================

# CHIS current asthma prevalence, all California counties, from the CA Health
# and Human Services Open Data Portal (CKAN), as in
# clean_asthma_prevalence_CHIS.R. Downloaded once and saved here; later runs
# read the saved copy. Delete it to download again.
chis_resource_id <- "a440b99b-ccc6-473c-bea1-2baf36b05dbe"
chis_download    <- "data/raw/baseline_health_outcomes/chis_current_asthma_ckan.csv"
chis_years    <- "2021-2022"
age_label     <- "0-17 years"
k             <- if (exists("impute_k_neighbours")) impute_k_neighbours else 3

msg_suppressed <- "Prevalence not available due to unreliable estimate"
pat_unstable   <- "statistically unstable"

# Children per SFBA county, for weighted means: by_county.csv of a tract-level
# HIA run (run_11s2 analysed population). NULL = newest hia_tract_* folder.
hia_dir  <- NULL
kids_run <- "run_11s2"

# =============================================================================
# B. CHIS county rates, all California counties (as clean_chis())
# =============================================================================

dash <- function(x) str_replace_all(x, "–", "-")
ca   <- load_ca_county_centroids() |> select(geoid, name)

fetch_all_ckan <- function(resource_id, query, limit = 500) {
  base_url    <- "https://data.chhs.ca.gov/api/3/action/datastore_search"
  offset      <- 0
  all_records <- list()
  repeat {
    url <- paste0(base_url, "?resource_id=", resource_id,
                  "&q=", utils::URLencode(query), "&limit=", limit, "&offset=", offset)
    records <- httr::GET(url) |>
      httr::content(as = "parsed", type = "application/json") |>
      purrr::pluck("result", "records")
    if (length(records) == 0) break
    all_records[[length(all_records) + 1]] <- records
    offset <- offset + limit
  }
  bind_rows(all_records)
}

if (file.exists(chis_download)) {
  message("Reading saved CHIS download: ", chis_download)
  raw <- read_csv(chis_download, col_types = cols(.default = col_character()), show_col_types = FALSE)
} else {
  message("Downloading CHIS ", chis_years, " asthma data from CKAN...")
  raw <- fetch_all_ckan(chis_resource_id, chis_years) |>
    mutate(across(everything(), as.character))
  if (nrow(raw) == 0) stop("CKAN returned no rows (check the connection and chis_resource_id).")
  dir.create(dirname(chis_download), recursive = TRUE, showWarnings = FALSE)
  write_csv(raw, chis_download)
  message(sprintf("Saved %d rows to %s", nrow(raw), chis_download))
}
for (v in c("YEARS", "COUNTY", "AGE GROUP", "CURRENT PREVALENCE", "COMMENT"))
  if (!v %in% names(raw)) stop("CHIS data has no column '", v, "' (columns: ",
                               paste(names(raw), collapse = ", "), ").")
d <- raw |>
  mutate(YEARS = dash(as.character(YEARS)), age_raw = dash(`AGE GROUP`),
         comment = str_trim(coalesce(as.character(COMMENT), "")),
         mx = suppressWarnings(as.numeric(`CURRENT PREVALENCE`)) / 100) |>
  filter(YEARS == chis_years, age_raw == age_label)
if (nrow(d) == 0) stop("No CHIS rows for ", chis_years, " / ", age_label, ".")

state_mx <- d$mx[d$COUNTY == "California"]
if (length(state_mx) != 1 || is.na(state_mx)) stop("No California rate for ", age_label, ".")

cty <- d |>
  filter(COUNTY %in% ca$name) |>
  transmute(geoid = ca$geoid[match(COUNTY, ca$name)], county = COUNTY, mx,
            q_flag = case_when(comment == msg_suppressed        ~ 1L,
                               str_detect(comment, pat_unstable) ~ 2L,
                               !is.na(mx)                        ~ 0L,
                               TRUE                              ~ 3L),
            mx = if_else(q_flag == 1L, NA_real_, mx))
published <- filter(cty, q_flag %in% c(0L, 2L), !is.na(mx))

message(sprintf("CHIS %s, %s: %d counties (%d published: %d reliable, %d unstable; %d suppressed). California: %.1f%%",
                chis_years, age_label, nrow(cty), nrow(published), sum(published$q_flag == 0),
                sum(published$q_flag == 2), sum(cty$q_flag == 1), 100 * state_mx))

# Mean of the k nearest counties with a published estimate, excluding the
# county itself (so the same function serves imputation and leave-one-out)
nb <- ca_county_neighbours()                           # geoid, nb_geoid, dist_km, rank
knn_mean <- function(g) {
  cand <- nb |>
    filter(geoid == g, nb_geoid %in% published$geoid) |>
    arrange(dist_km) |>
    head(k)
  tibble(geoid = g, mx_knn = mean(published$mx[match(cand$nb_geoid, published$geoid)]),
         donors = paste(ca$name[match(cand$nb_geoid, ca$geoid)], collapse = ", "))
}

# =============================================================================
# C. SFBA: rates under each method, and their means
# =============================================================================

if (is.null(hia_dir)) {
  dirs <- list.dirs(load_project("port_elec")$paths$results, recursive = FALSE)
  dirs <- dirs[grepl("^hia_tract_\\d{8}_\\d{6}$", basename(dirs))]
  hia_dir <- if (length(dirs)) sort(dirs, decreasing = TRUE)[1] else NA
}
f_kids <- if (!is.na(hia_dir)) list.files(hia_dir, "^by_county\\.csv$", recursive = TRUE, full.names = TRUE)[1] else NA
kids <- if (!is.na(f_kids)) {
  read_csv(f_kids, col_types = cols(county = "c", .default = col_guess()), show_col_types = FALSE) |>
    filter(run_id == kids_run) |>
    distinct(geoid = county, children = P)
} else {
  warning("No by_county.csv found: weighted means skipped (set hia_dir).", call. = FALSE)
  tibble(geoid = sfba_fips, children = NA_real_)
}

sfba <- filter(cty, geoid %in% sfba_fips)
sfba <- sfba |>
  left_join(bind_rows(lapply(sfba$geoid, knn_mean)), by = "geoid") |>
  left_join(kids, by = "geoid") |>
  mutate(status     = c(`0` = "reliable", `1` = "SUPPRESSED", `2` = "unstable", `3` = "none")[as.character(q_flag)],
         mx_state   = if_else(q_flag == 1L, state_mx, mx),   # published, else California
         mx_knnfill = if_else(q_flag == 1L, mx_knn, mx))     # published, else k nearest

message("\n== SFBA counties, child asthma prevalence (%) ==")
sfba |>
  transmute(county, status, published = round(100 * mx, 1),
            if_state = round(100 * mx_state, 1), if_knn = round(100 * mx_knnfill, 1),
            knn_donors = if_else(q_flag == 1L, donors, ""), children) |>
  arrange(desc(status == "SUPPRESSED"), county) |>
  print(n = Inf, width = Inf)

wmean <- function(x, w) if (all(is.na(w))) NA_real_ else weighted.mean(x, w, na.rm = TRUE)
pub <- filter(sfba, q_flag %in% c(0L, 2L))
means <- tibble(
  rates = c("Published counties only", "All 9: suppressed = California rate",
            paste0("All 9: suppressed = mean of ", k, " nearest")),
  n_counties  = c(nrow(pub), nrow(sfba), nrow(sfba)),
  mean        = 100 * c(mean(pub$mx), mean(sfba$mx_state), mean(sfba$mx_knnfill)),
  weighted    = 100 * c(wmean(pub$mx, pub$children), wmean(sfba$mx_state, sfba$children),
                        wmean(sfba$mx_knnfill, sfba$children))
)
message("\n== SFBA mean prevalence (%), simple and weighted by children ==")
print(mutate(means, across(c(mean, weighted), ~ round(.x, 2))), width = Inf)
message(sprintf("California rate: %.2f%%", 100 * state_mx))

# =============================================================================
# D. Leave-one-out: predict each published county as if it were suppressed
# =============================================================================

loo <- published |>
  left_join(bind_rows(lapply(published$geoid, knn_mean)), by = "geoid") |>
  mutate(pred_state = state_mx, err_state = pred_state - mx, err_knn = mx_knn - mx,
         sfba = geoid %in% sfba_fips)

score <- function(x, label) {
  x |> summarise(
    targets     = label,
    n           = n(),
    bias_state  = 100 * mean(err_state),        mae_state  = 100 * mean(abs(err_state)),
    rmse_state  = 100 * sqrt(mean(err_state^2)),
    bias_knn    = 100 * mean(err_knn, na.rm = TRUE), mae_knn = 100 * mean(abs(err_knn), na.rm = TRUE),
    rmse_knn    = 100 * sqrt(mean(err_knn^2, na.rm = TRUE)),
    knn_closer  = mean(abs(err_knn) < abs(err_state), na.rm = TRUE)   # share of counties
  )
}
scores <- bind_rows(
  score(loo,                         "All published counties"),
  score(filter(loo, q_flag == 0L),   "Reliable only (q_flag 0)"),
  score(filter(loo, sfba),           "SFBA published counties")
)

message("\n== Leave-one-out errors, percentage points (prediction - published) ==")
message("bias = mean error, mae = mean absolute error, rmse = root mean square error;")
message("knn_closer = share of counties the nearest-county mean predicts better")
print(mutate(scores, across(where(is.double), ~ round(.x, 2))), width = Inf)

message("\n== SFBA published counties: predictions ==")
loo |>
  filter(sfba) |>
  transmute(county, status = if_else(q_flag == 0L, "reliable", "unstable"),
            published = round(100 * mx, 1), state = round(100 * pred_state, 1),
            knn = round(100 * mx_knn, 1), donors) |>
  print(n = Inf, width = Inf)
