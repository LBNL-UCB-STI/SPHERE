# =============================================================================
# clean_asthma_prevalence_CHIS.R — CHIS 2021-2022 current asthma prevalence
#
# Adult (18+) and child (0-17) current asthma prevalence by county and state.
# Suppressed county cells are imputed from the nearest California counties
# (centroid distance), following the same approach as
# clean_ihd_mortality_CDC.R.
#
# Source: CHIS current asthma prevalence, CA Health and Human Services Open
#   Data Portal (data.chhs.ca.gov), resource a440b99b-ccc6-473c-bea1-2baf36b05dbe.
#   Read from chis_raw_file (data/raw/...). If that file does not exist, the
#   table is downloaded through the CKAN API and saved there, so later runs
#   (and results) do not change if the published table is revised.
# CDPH suppresses CHIS prevalence estimates when the relative standard error
# (SE / estimate) is 0.5 or more ("Prevalence not available due to unreliable
# estimate") and marks other imprecise estimates as statistically unstable.
#
# q_flag (pipeline-wide convention):
#   0 = reliable estimate, reported as-is
#   1 = suppressed cell; prevalence imputed (recorded in impute_src):
#         a. mean of the impute_k_neighbours (config.R, default 3) nearest
#            California counties, by centroid distance, with a published
#            estimate (q_flag 0 or 2) for the same age group
#         b. California, same age group (if no county has an estimate)
#       A suppressed cell with neither becomes q_flag 3.
#   2 = statistically unstable estimate, observed rate retained — use with
#       caution
#   3 = no estimate exists at this geography under any reliability tier
#       (not published, or suppressed with no donor available)
#
# Uncertainty of an imputed prevalence: CDPH suppresses an estimate because
# its relative standard error (RSE) is 0.5 or more, so the county's own
# estimate is known to be at least that uncertain. Imputed values are given
# RSE = rse_suppressed (0.5): se = 0.5 x mx, and a log-scale 95% CI,
#   mx x exp(+/- 1.96 x 0.5)  =  0.38 x mx  to  2.66 x mx   (capped at 1),
# matching the lognormal rate draws in hia_person.R. (The same idea as the
# 1-9 limit on suppressed counts in clean_ihd_mortality_CDC.R: the suppression
# rule tells us something about the hidden value.)
#
# mx is a proportion (CHIS percentages / 100).
# Geography: SFBA counties and California are written; every other California
#   county is read as a possible neighbour only. County GEOIDs and names from
#   load_ca_county_centroids() (R/geo.R; names from ca_county_names in config.R).
#   race_grp = race_labels[["Total"]], sex_grp = "Both".
# Each output is checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)
library(httr)
library(jsonlite)

source("config.R")   # sfba_names, race_labels, check_outcome(), impute_nearest()

# =============================================================================
# A. Settings
# =============================================================================

resource_id   <- "a440b99b-ccc6-473c-bea1-2baf36b05dbe"
chis_raw_file <- "data/raw/baseline_health_outcomes/current-asthma-prevalence-by-county-2015-2022_CHIS.csv"   # your saved copy
chis_years    <- "2021-2022"
state_name  <- "California"

msg_suppressed <- "Prevalence not available due to unreliable estimate"
rse_suppressed <- 0.5   # CDPH suppresses estimates with RSE >= 0.5; RSE given to imputed values
pat_unstable   <- "statistically unstable"

chis_outputs <- list(
  adult = list(
    otcm_suffix = " (adults)",
    age_recode  = c("18+ years" = "18 plus", "18-64 years" = "18 to 64",
                    "65+ years" = "65 plus"),
    file        = "data/processed/adult_current_asthma_state_county_2021_2022_CHIS.csv"
  ),
  child = list(
    otcm_suffix = " (children)",
    age_recode  = c("0-4 years" = "0 to 4", "5-17 years" = "5 to 17",
                    "0-17 years" = "0 to 17"),
    file        = "data/processed/child_current_asthma_state_county_2021_2022_CHIS.csv"
  )
)

# California counties: GEOID and name (R/geo.R)
ca_cty <- load_ca_county_centroids() |> select(geoid, name)

# =============================================================================
# B. Raw data: saved file, or CKAN download (saved for later runs)
# =============================================================================

fetch_all_ckan <- function(resource_id, query, limit = 500) {
  base_url    <- "https://data.chhs.ca.gov/api/3/action/datastore_search"
  offset      <- 0
  all_records <- list()
  repeat {
    url <- paste0(base_url, "?resource_id=", resource_id,
                  "&q=", URLencode(query), "&limit=", limit, "&offset=", offset)
    records <- GET(url) |> content(as = "parsed", type = "application/json") |>
      pluck("result", "records")
    if (length(records) == 0) break
    all_records[[length(all_records) + 1]] <- records
    offset <- offset + limit
  }
  bind_rows(all_records)
}

chis_cols <- c("COUNTY", "YEARS", "AGE GROUP", "CURRENT PREVALENCE",
               "95% CONFIDENCE INTERVAL", "COMMENT")

if (file.exists(chis_raw_file)) {
  chis <- read_csv(chis_raw_file, col_types = cols(.default = col_character()),
                   show_col_types = FALSE)
  message(sprintf("Read %d CHIS rows from %s", nrow(chis), chis_raw_file))
} else {
  message("No saved CHIS file (", chis_raw_file, "); downloading ", chis_years, " data...")
  chis <- fetch_all_ckan(resource_id, chis_years) |> mutate(across(everything(), as.character))
  dir.create(dirname(chis_raw_file), recursive = TRUE, showWarnings = FALSE)
  write_csv(chis, chis_raw_file)
  message(sprintf("Downloaded %d rows; saved to %s", nrow(chis), chis_raw_file))
}

miss_cols <- setdiff(chis_cols, names(chis))
if (length(miss_cols) > 0)
  stop("CHIS data lacks column(s): ", paste(miss_cols, collapse = ", "),
       "\n  Columns found: ", paste(names(chis), collapse = ", "))

not_county <- setdiff(unique(chis$COUNTY), c(ca_cty$name, state_name))
if (length(not_county) > 0)
  message("CHIS areas that are not single California counties (not used): ",
          paste(not_county, collapse = "; "))

# =============================================================================
# C. Helpers
# =============================================================================

dash <- function(x) str_replace_all(x, "–", "-")

# One outcome (adult or child): clean and flag every California county and
# the state; complete the grid for the output areas (SFBA counties + state).
clean_chis <- function(data, age_recode, otcm_suffix) {

  d <- data |>
    mutate(YEARS = dash(as.character(YEARS)), age_raw = dash(`AGE GROUP`)) |>
    filter(YEARS == chis_years, COUNTY %in% c(ca_cty$name, state_name),
           age_raw %in% names(age_recode))

  if (nrow(d) == 0) stop("No CHIS rows for ", chis_years, otcm_suffix, " — check YEARS / AGE GROUP labels.")

  dups <- count(d, COUNTY, age_raw) |> filter(n > 1)
  if (nrow(dups) > 0) stop("Duplicate CHIS rows for: ",
                           paste(dups$COUNTY, dups$age_raw, sep = " / ", collapse = "; "))

  d <- d |>
    mutate(
      ci       = dash(`95% CONFIDENCE INTERVAL`),
      mx       = suppressWarnings(as.numeric(`CURRENT PREVALENCE`)) / 100,
      mx_lower = as.numeric(str_match(ci, "([0-9.]+)\\s*-\\s*([0-9.]+)")[, 2]) / 100,
      mx_upper = as.numeric(str_match(ci, "([0-9.]+)\\s*-\\s*([0-9.]+)")[, 3]) / 100,
      comment  = str_trim(coalesce(as.character(COMMENT), "")),
      age_grp  = unname(age_recode[age_raw]),
      q_flag   = case_when(
        comment == msg_suppressed          ~ 1L,
        str_detect(comment, pat_unstable)  ~ 2L,
        comment == "" & !is.na(mx)         ~ 0L,
        comment == "" &  is.na(mx)         ~ 3L,
        TRUE                               ~ NA_integer_
      )
    )

  unknown <- unique(d$comment[is.na(d$q_flag)])
  if (length(unknown) > 0) {
    warning("Unrecognised CHIS comment(s), treated as unstable (2) if a value ",
            "is given, else 3: ", paste(unknown, collapse = " | "))
    d <- mutate(d, q_flag = coalesce(q_flag, if_else(is.na(mx), 3L, 2L)))
  }

  # Suppressed cells carry no value of their own
  d <- d |>
    mutate(across(c(mx, mx_lower, mx_upper), ~ if_else(q_flag == 1L, NA_real_, .x))) |>
    select(COUNTY, age_grp, mx, mx_lower, mx_upper, q_flag)

  # Output areas: every SFBA county and the state x age group appears;
  # unpublished cells become q_flag 3. Other counties: published rows only.
  out_areas <- c(sfba_names, state_name)
  bind_rows(
    expand_grid(COUNTY = out_areas, age_grp = unname(age_recode)) |>
      left_join(d, by = c("COUNTY", "age_grp")) |>
      mutate(q_flag = coalesce(q_flag, 3L), is_output = TRUE),
    d |> filter(!COUNTY %in% out_areas) |> mutate(is_output = FALSE)
  ) |>
    mutate(
      geolevl  = if_else(COUNTY == state_name, "state", "county"),
      geoid    = if_else(geolevl == "state", ca_fips, ca_cty$geoid[match(COUNTY, ca_cty$name)]),
      otcm_nm  = paste0("Current asthma prevalence", otcm_suffix),
      sex_grp  = "Both",
      race_grp = race_labels[["Total"]],
      source   = "CHIS",
      mx_name  = "prevalence",
      year     = chis_years
    ) |>
    rename(lctn_nm = COUNTY)
}

# Impute suppressed output county cells: nearest counties, else the state
impute_chis <- function(d) {

  d <- d |>
    mutate(row_id     = row_number(),
           impute_src = NA_character_,
           n_imputed  = 0L)

  need <- filter(d, is_output, geolevl == "county", q_flag == 1L)
  if (nrow(need) == 0) return(select(d, -row_id, -is_output))

  # a. nearest counties with a published estimate, same age group
  nn <- impute_nearest(
    need   = need,
    donors = filter(d, geolevl == "county", q_flag %in% c(0L, 2L), !is.na(mx)) |>
      mutate(se = 0),                # point estimate only; uncertainty from the RSE rule
    by     = "age_grp",
    method = "mean"
  ) |>
    as_tibble() |>
    mutate(impute_src = paste0("mean of ", n_nb, " nearest counties (", county_names(nb_geoids), ")"))

  # b. California, same age group
  st <- need |>
    filter(!row_id %in% nn$row_id) |>
    select(row_id, age_grp) |>
    inner_join(d |> filter(geolevl == "state", q_flag %in% c(0L, 2L), !is.na(mx)) |>
                 select(age_grp, mx_imp = mx),
               by = "age_grp") |>
    mutate(impute_src = "California, same age group")

  # Point estimate from the donors; uncertainty from the suppression rule (RSE 0.5)
  imp <- bind_rows(select(nn, row_id, mx_imp, impute_src), st) |>
    mutate(se_imp = rse_suppressed * mx_imp)
  ci  <- ci_from_se(imp$mx_imp, imp$se_imp, cap = 1)
  imp <- imp |>
    transmute(row_id, mx = mx_imp, mx_lower = ci$lower, mx_upper = ci$upper,
              impute_src, n_imputed = 1L)

  d <- rows_update(d, imp, by = "row_id")

  no_donor <- setdiff(need$row_id, imp$row_id)
  if (length(no_donor) > 0) {
    warning(sprintf("%d suppressed county cell(s) have no donor — set to q_flag 3.",
                    length(no_donor)))
    d <- d |> mutate(q_flag     = if_else(row_id %in% no_donor, 3L, q_flag),
                     impute_src = if_else(row_id %in% no_donor, "no donor", impute_src))
  }

  select(d, -row_id, -is_output)
}

# =============================================================================
# D. Clean, impute, write (SFBA counties + state only)
# =============================================================================

chis_clean <- map(chis_outputs, ~ clean_chis(chis, .x$age_recode, .x$otcm_suffix))

n_cty <- n_distinct(chis_clean$adult$geoid[chis_clean$adult$geolevl == "county"])
message(sprintf("California counties available as neighbours: %d", n_cty))

chis_imp <- map(chis_clean, ~ impute_chis(.x) |>
                  filter(geolevl == "state" | geoid %in% sfba_fips))

iwalk(chis_imp, function(d, nm) {
  message(sprintf("\n--- %s asthma: %d rows ---", nm, nrow(d)))
  print(count(d, geolevl, q_flag))
  if (any(d$n_imputed > 0)) print(count(filter(d, n_imputed > 0), lctn_nm, age_grp, impute_src))

  ok <- with(filter(d, !is.na(mx)), all(mx_lower <= mx + 1e-12 & mx <= mx_upper + 1e-12, na.rm = TRUE))
  if (!ok) warning(nm, ": some CIs do not contain the rate.")
  if (any(is.na(d$mx) & d$q_flag != 3L)) warning(nm, ": missing rates outside q_flag 3.")
  if (anyNA(d$geoid)) stop(nm, ": missing geoid for ", paste(unique(d$lctn_nm[is.na(d$geoid)]), collapse = ", "))

  out <- d |>
    select(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp,
           otcm_nm, year, source, mx_name, mx, mx_lower, mx_upper,
           q_flag, n_imputed, impute_src)
  check_outcome(out, paste("CHIS", nm, "asthma"))
  write_csv(out, chis_outputs[[nm]]$file)
  message("Saved ", chis_outputs[[nm]]$file)
})

rm(chis, chis_clean, chis_imp)
gc()
