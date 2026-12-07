# =============================================================================
# ihd_mortality_cdc.R — clean 2019 CDC WONDER IHD mortality rates
#
# State and county rates by age, sex and race/ethnicity. Suppressed county
# cells are imputed from the nearest California counties (centroid distance)
# in the same demographic stratum.
#
# Sources: CDC WONDER Underlying Cause of Death 1999-2020, 2019, ICD-10 I20-I25,
# Ten-Year Age Groups, Show Suppressed and Show Zero Values on. One export per
# row of `files` (section A); county exports cover ALL California counties.
#   State by age:           http://wonder.cdc.gov/controller/saved/D76/D474F974
#   County by age/sex/race: http://wonder.cdc.gov/controller/saved/D76/D476F903
#
# q_flag (pipeline-wide convention):
#   0 = reliable estimate, reported as-is
#   1 = includes suppressed fragments (underlying count 1-9) and the minimum
#       possible count is < 20. A suppressed fragment's rate is imputed as the
#       pooled rate (total deaths / total population) of the
#       impute_k_neighbours (config.R, default 3) nearest California counties,
#       by centroid distance, with an observed count in the same stratum
#       (age x sex x race x Hispanic origin). Fallbacks, in order (recorded in
#       impute_src):
#         a. nearest counties, same stratum
#         b. California, same stratum (if no county has a rate)
#         c. midpoint of 1-9 (no rate anywhere; also used for state cells)
#       The imputed count (rate x population) is limited to 1-9, the known
#       range of a suppressed count.
#   2 = low/unstable count (< 20 deaths), observed rate retained — use with
#       caution
#   3 = no estimate exists at this geography under any reliability tier
#       (no rate for this stratum or no usable population denominator)
#
# Rates and 95% CIs are computed from counts and population estimates rather
# than taken from WONDER's rate columns:
#   - observed fragment: Poisson variance = count
#   - imputed fragment:  variance = (SE of the pooled rate x population)^2,
#                        SE of the pooled rate = sqrt(sum count_i) /
#                        sum population_i (Poisson)
#   - midpoint fallback: variance of a uniform count on 1-9
#   - groups (race/ethnicity groups, Both sexes, ...) sum counts and variances
#     across fragments. A group with no imputed fragment gets an exact Poisson
#     CI for its count; a group with imputed fragments gets a log-scale CI,
#     mx x exp(+/- 1.96 x SE/count), matching the lognormal rate draws in
#     hia_person.R.
#
# Deaths with Hispanic origin "Not Stated" are counted as non-Hispanic in
# their stated race group: they add to that group's deaths but not its
# population (they are already in the population under some origin). Their
# share of deaths is reported per file, since a large share inflates
# non-Hispanic rates and deflates Hispanic ones.
#   "Not Stated" cells have no population of their own, so their rate is
#   expressed per non-Hispanic person of the same race (pop_lambda). A
#   suppressed "Not Stated" cell takes the neighbours' pooled "Not Stated"
#   rate (same race), times its own non-Hispanic population.
#
# Race/ethnicity: output race_grp uses the IHME labels in config.R
# (race_labels). WONDER reports race and Hispanic origin separately, so each
# group comes from the file that gives it with the least suppression (`role`):
#   Hispanic (any race):   the Hispanic cell of the Hispanic-origin-only file
#   non-Hispanic races:    race x Not Hispanic + race x Not Stated cells of the
#                          race x Hispanic-origin file
#   Total:                 files not split by race or Hispanic origin
# WONDER races map via wonder_race_map (bridged race; single-race "Asian" and
# "Native Hawaiian or Other Pacific Islander" would be summed into Asian /
# Pacific Islander). Cells outside a file's role are imputed (they can serve
# as neighbours) but not used in the output.
#
# Geography: SFBA counties and California (2010-vintage county GEOIDs; no SFBA
# county changed between 2010 and 2019). Other California counties in the
# WONDER county files are used as imputation neighbours only, so export the
# county files for ALL California counties.
# Units: deaths per person per year.
#
# Counts are not written to the output (CDC WONDER data use terms).
# =============================================================================

library(tidyverse)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

raw_dir  <- "data/raw/baseline_health_outcomes"
out_file <- "data/processed/ihd_mortality_county_state_2019_CDC.csv"

# role: which output race/ethnicity groups a file supplies (section E)
#   "total"        files not split by race or Hispanic origin -> Total
#   "hispanic"     split by Hispanic origin only              -> Hispanic
#   "non_hispanic" split by race x Hispanic origin            -> non-Hispanic
#                  White, Black, AIAN, Asian / PI (Not Hispanic + Not Stated)
# Every cell of every file is read and imputed (all can serve as neighbours);
# cells outside a file's role are not used in the output, so no deaths are
# counted twice.
#
# Each output group needs a file for both sexes and one split by sex. A file
# without a Sex column is read as sex "Both".
#                       Total          Hispanic          non-Hispanic races
#   state,  both sexes  age            age_hisp          age_race_hisp
#   state,  by sex      age_sex        age_sex_hisp      age_sex_race (race x Hispanic origin)
#   county, both sexes  age            age_hisp          in age_sex_race_hisp (see below)
#   county, by sex      age_sex        age_sex_hisp      age_sex_race_hisp
# County age_sex_race_hisp: exported as Female, Male and Both sexes separately
# (one export was too large) and combined into one file, so it also holds the
# both-sexes race rows. Do not also list ihd_mortality_county_2019_CDC_age_race_hisp.csv:
# its rows would duplicate those (the duplicate-strata check stops the script).
files <- tribble(
  ~file,                                                  ~geolevl, ~role,
  "ihd_mortality_state_2019_CDC_age.csv",                 "state",  "total",
  "ihd_mortality_state_2019_CDC_age_sex.csv",             "state",  "total",
  "ihd_mortality_state_2019_CDC_age_hisp.csv",            "state",  "hispanic",
  "ihd_mortality_state_2019_CDC_age_sex_hisp.csv",        "state",  "hispanic",
  "ihd_mortality_state_2019_CDC_age_race_hisp.csv",       "state",  "non_hispanic",
  "ihd_mortality_state_2019_CDC_age_sex_race.csv",        "state",  "non_hispanic",
  "ihd_mortality_county_2019_CDC_age.csv",                "county", "total",
  "ihd_mortality_county_2019_CDC_age_sex.csv",            "county", "total",
  "ihd_mortality_county_2019_CDC_age_hisp.csv",           "county", "hispanic",
  "ihd_mortality_county_2019_CDC_age_sex_hisp.csv",       "county", "hispanic",
  "ihd_mortality_county_2019_CDC_age_sex_race_hisp.csv",  "county", "non_hispanic"
)
stopifnot("files$role must be total, hispanic or non_hispanic" =
            all(files$role %in% c("total", "hispanic", "non_hispanic")))

otcm_nm <- "Ischemic heart disease mortality"
yr      <- "2019"

supp_lo          <- 1    # WONDER suppresses sub-national counts of 1-9
supp_hi          <- 9
unreliable_below <- 20   # WONDER flags rates on < 20 deaths as unreliable
ns_warn_share    <- 0.02 # warn if "Not Stated" deaths could exceed this share

hisp_ns <- "Not Stated"              # WONDER Hispanic Origin values
hisp_nh <- "Not Hispanic or Latino"
hisp_h  <- "Hispanic or Latino"

geoid_width <- c(state = 2, county = 5)

# WONDER column names -> standard names (first match used)
wonder_cols <- list(
  geoid    = c("County Code", "State Code"),
  lctn_nm  = c("County", "State"),
  age_grp  = c("Ten-Year Age Groups"),
  sex_grp  = c("Sex"),
  race_grp = c("Race", "Single Race 6"),
  hisp_grp = c("Hispanic Origin")
)
# Value used when a file is not stratified by a dimension.
strata_default <- c(age_grp = "All ages", sex_grp = "Both",
                    race_grp = "Total", hisp_grp = "Total")

# WONDER race (bridged "Race" or "Single Race 6") -> race_labels (config.R).
# Applied to non-Hispanic fragments only. Races not listed have no IHME
# category and are dropped (e.g. "More than one race").
wonder_race_map <- c(
  "White"                                     = race_labels[["White"]],
  "Black or African American"                 = race_labels[["Black"]],
  "American Indian or Alaska Native"          = race_labels[["AIAN"]],
  "Asian or Pacific Islander"                 = race_labels[["Asian"]],
  "Asian"                                     = race_labels[["Asian"]],
  "Native Hawaiian or Other Pacific Islander" = race_labels[["Asian"]]
)

age_recode <- c(
  "< 1 year"    = "< 1",      "1-4 years"   = "1 to 4",
  "5-14 years"  = "5 to 14",  "15-24 years" = "15 to 24",
  "25-34 years" = "25 to 34", "35-44 years" = "35 to 44",
  "45-54 years" = "45 to 54", "55-64 years" = "55 to 64",
  "65-74 years" = "65 to 74", "75-84 years" = "75 to 84",
  "85+ years"   = "85 plus",  "All ages"    = "All ages"
)

# =============================================================================
# B. Helpers
# =============================================================================

# Exact Poisson limits for a count x
pois_lo <- function(x) if_else(x > 0, qchisq(0.025, 2 * x) / 2, 0)
pois_hi <- function(x) qchisq(0.975, 2 * (x + 1)) / 2

# Handles rows where observed population is 0 or NA
no_pop <- function(p) is.na(p) | p <= 0

# Read one WONDER export into standard fragment rows
read_wonder <- function(path, geolevl) {
  df <- read_csv(path, col_types = cols(.default = col_character()),
                 show_col_types = FALSE)

  # Drop WONDER's Total rows and the notes block (no geoid)
  if ("Notes" %in% names(df)) df <- filter(df, is.na(Notes) | Notes != "Total")

  for (nm in names(wonder_cols)) {
    hit <- intersect(wonder_cols[[nm]], names(df))[1]
    if (!is.na(hit)) df <- rename(df, !!nm := all_of(hit))
  }
  df <- filter(df, !is.na(geoid))

  for (nm in names(strata_default)) {
    if (!nm %in% names(df)) df[[nm]] <- strata_default[[nm]]
  }
  if (!"lctn_nm" %in% names(df)) df$lctn_nm <- NA_character_

  df |>
    transmute(
      file     = basename(path),
      geoid    = if (geolevl %in% names(geoid_width))
                   str_pad(geoid, geoid_width[[geolevl]], "left", "0") else geoid,
      geolevl  = geolevl,
      lctn_nm  = str_remove(lctn_nm, " County, [A-Z]{2}$"),
      age_grp  = recode(age_grp, !!!age_recode),
      sex_grp, race_grp, hisp_grp,
      Population = suppressWarnings(as.numeric(Population)),
      deaths_obs = suppressWarnings(as.numeric(Deaths)),
      status = case_when(
        Deaths == "Suppressed" ~ "suppressed",
        !is.na(deaths_obs)     ~ "observed",
        TRUE                   ~ "missing"
      )
    )
}

# Report the share of deaths with Hispanic origin "Not Stated" (bounded,
# since some are suppressed). Returns the per-file summary.
report_not_stated <- function(frag) {
  frag |>
    filter(age_grp != "Not Stated", hisp_grp != "Total") |>
    mutate(ns = hisp_grp == "Not Stated") |>
    group_by(file, ns) |>
    summarise(lo = sum(deaths_obs, na.rm = TRUE) + supp_lo * sum(status == "suppressed"),
              hi = sum(deaths_obs, na.rm = TRUE) + supp_hi * sum(status == "suppressed"),
              .groups = "drop") |>
    pivot_wider(names_from = ns, values_from = c(lo, hi), values_fill = 0) |>
    transmute(file,
              ns_share_min = lo_TRUE / (lo_TRUE + hi_FALSE),
              ns_share_max = hi_TRUE / (hi_TRUE + lo_FALSE))
}

strata_cols <- c("age_grp", "sex_grp", "race_grp", "hisp_grp")
var_uniform <- ((supp_hi - supp_lo + 1)^2 - 1) / 12   # variance of a uniform count on 1-9

# Impute suppressed fragments: nearest California counties in the same
# stratum, else California, else the midpoint of 1-9. Adds deaths_pt,
# deaths_var, deaths_min, impute_src and frag_q to every fragment.
impute_ihd <- function(frag) {
  frag <- frag |>
    mutate(
      has_pop = !no_pop(pop_lambda),
      mx_obs  = if_else(status == "observed" & has_pop, deaths_obs / pop_lambda, NA_real_),
      se_obs  = if_else(status == "observed" & has_pop, sqrt(deaths_obs) / pop_lambda, NA_real_)
    )
  need <- filter(frag, status == "suppressed", has_pop)

  # a. nearest counties, same stratum
  nn <- impute_nearest(
    need   = filter(need, geolevl == "county"),
    donors = frag |> filter(geolevl == "county", status == "observed", has_pop) |>
      transmute(geoid, age_grp, sex_grp, race_grp, hisp_grp, count = deaths_obs, pop = pop_lambda),
    by     = strata_cols,
    method = "pooled"
  ) |>
    as_tibble() |>
    mutate(impute_src = paste0("pooled rate of ", n_nb, " nearest counties (", county_names(nb_geoids), ")"))

  # b. California, same stratum
  st <- need |>
    filter(geolevl == "county", !row_id %in% nn$row_id) |>
    select(row_id, all_of(strata_cols)) |>
    inner_join(frag |> filter(geolevl == "state", geoid == ca_fips, status == "observed", has_pop) |>
                 select(all_of(strata_cols), mx_imp = mx_obs, se_imp = se_obs),
               by = strata_cols) |>
    transmute(row_id, mx_imp, se_imp, impute_src = "California rate, same stratum")

  donors <- bind_rows(select(nn, row_id, mx_imp, se_imp, impute_src), st)

  frag |>
    left_join(donors, by = "row_id") |>
    mutate(
      imputed  = status == "suppressed" & has_pop & !is.na(mx_imp),
      midpoint = status == "suppressed" & has_pop &  is.na(mx_imp),
      deaths_pt = case_when(
        status == "observed" ~ deaths_obs,
        imputed              ~ pmin(pmax(mx_imp * pop_lambda, supp_lo), supp_hi),
        midpoint             ~ (supp_lo + supp_hi) / 2
      ),
      deaths_var = case_when(
        status == "observed" ~ deaths_obs,
        imputed              ~ (se_imp * pop_lambda)^2,
        midpoint             ~ var_uniform
      ),
      deaths_min = case_when(status == "observed"   ~ deaths_obs,
                             status == "suppressed" ~ supp_lo),
      impute_src = case_when(
        status == "suppressed" & !has_pop ~ "not imputed (no population)",
        midpoint                          ~ "midpoint of 1-9 (no rate in any donor)",
        imputed                           ~ impute_src,
        TRUE                              ~ NA_character_
      ),
      frag_q = case_when(status == "suppressed"                               ~ 1L,
                         status == "observed" & deaths_obs < unreliable_below ~ 2L,
                         status == "observed"                                 ~ 0L,
                         TRUE                                                 ~ 3L)
    ) |>
    select(-has_pop, -mx_obs, -se_obs, -mx_imp, -se_imp, -imputed, -midpoint)
}

# =============================================================================
# C. Read all files as fragments
# =============================================================================

frag_raw <- files |>
  pmap_dfr(function(file, geolevl, role) {
    f <- file.path(raw_dir, file)
    if (!file.exists(f)) stop("WONDER file not found: ", f)
    read_wonder(f, geolevl) |> mutate(role = role)
  })

# "Not Stated" Hispanic origin: report share of deaths
ns_share <- report_not_stated(frag_raw)
if (nrow(ns_share) > 0) {
  message("Deaths with Hispanic origin 'Not Stated' (counted as non-Hispanic), share of deaths:")
  pwalk(ns_share, function(file, ns_share_min, ns_share_max) {
    message(sprintf("  %-50s %.2f%% to %.2f%%", file, 100 * ns_share_min, 100 * ns_share_max))
  })
  if (any(ns_share$ns_share_max > ns_warn_share)) {
    warning("'Not Stated' deaths may exceed ", 100 * ns_warn_share,
            "% of deaths in at least one file; counting them as non-Hispanic ",
            "inflates non-Hispanic rates and understates Hispanic rates.")
  }
}

# Deaths of unknown age have no denominator and are dropped.
# pop_lambda: the population a cell's rate is expressed per. For "Not Stated"
# cells this is the non-Hispanic population of the same stratum; Population
# is set to 0 so they add deaths, not people, when aggregated.
nh_pop <- frag_raw |>
  filter(hisp_grp == hisp_nh) |>
  select(geoid, geolevl, age_grp, sex_grp, race_grp, nh_pop = Population)

frag <- frag_raw |>
  filter(age_grp != "Not Stated") |>
  left_join(nh_pop, by = c("geoid", "geolevl", "age_grp", "sex_grp", "race_grp")) |>
  mutate(
    pop_lambda = if_else(hisp_grp == hisp_ns, nh_pop, Population),
    Population = if_else(hisp_grp == hisp_ns, 0, Population)
  ) |>
  select(-nh_pop) |>
  mutate(row_id = row_number())

# Each file must be grouped as its role needs (a WONDER export missing
# "Hispanic Origin" or "Race" in Group By would silently lose those groups)
grouping <- frag |>
  group_by(file, role) |>
  summarise(has_hisp = any(hisp_grp %in% c(hisp_h, hisp_nh, hisp_ns)),
            has_race = any(race_grp %in% names(wonder_race_map)), .groups = "drop")
bad_grp <- grouping |>
  filter((role %in% c("hispanic", "non_hispanic") & !has_hisp) |
         (role == "non_hispanic" & !has_race))
if (nrow(bad_grp) > 0)
  stop("WONDER file(s) not grouped as their role needs:\n",
       paste0("  ", bad_grp$file, " (role ", bad_grp$role, "): ",
              if_else(!bad_grp$has_hisp, "no Hispanic Origin categories", ""),
              if_else(!bad_grp$has_hisp & !bad_grp$has_race, "; ", ""),
              if_else(bad_grp$role == "non_hispanic" & !bad_grp$has_race, "no Race categories", ""),
              collapse = "\n"),
       "\n  Re-export with Group By including Hispanic Origin",
       " (and Race for race x Hispanic-origin files).")

dups <- frag |> count(geoid, geolevl, age_grp, sex_grp, race_grp, hisp_grp) |> filter(n > 1)
if (nrow(dups) > 0) stop("Duplicate strata across input files:\n",
                         paste(capture.output(print(dups)), collapse = "\n"))

unk_age <- setdiff(unique(frag$age_grp), age_recode)
if (length(unk_age) > 0) warning("Age groups not in age_recode: ", paste(unk_age, collapse = ", "))

# =============================================================================
# D. Impute suppressed fragments from the nearest counties
# =============================================================================

# Every county file must cover all California counties: imputation pools the
# nearest counties WITHIN the same file's strata, so a file limited to the SFBA
# leaves few or no donors (and a stratum where they are all suppressed is
# imputed from whatever single county remains).
cty_per_file <- frag |>
  filter(geolevl == "county") |>
  group_by(file) |>
  summarise(n_counties = n_distinct(geoid), .groups = "drop")
message("Counties per WONDER county file:")
print(cty_per_file)
short <- filter(cty_per_file, n_counties < nrow(load_ca_county_centroids()))
if (nrow(short) > 0)
  stop("These county files do not cover all ", nrow(load_ca_county_centroids()),
       " California counties: ", paste(short$file, collapse = ", "),
       "\n  Re-export them from WONDER with 'States: California' and no county selection.")

frag_imp <- impute_ihd(frag)

# =============================================================================
# E. Aggregate fragments into race/ethnicity groups and compute rates
# =============================================================================

# Fragments -> IHME race/ethnicity groups (config.R race_labels)
# Each file supplies only the groups of its role (see `files`)
frag_race <- frag_imp |>
  mutate(race_out = case_when(
    role == "total" &
      hisp_grp == strata_default[["hisp_grp"]] &
      race_grp == strata_default[["race_grp"]]               ~ race_labels[["Total"]],
    role == "hispanic" & hisp_grp == hisp_h                  ~ race_labels[["Hispanic"]],  # any race
    role == "non_hispanic" & hisp_grp %in% c(hisp_nh, hisp_ns) &
      race_grp %in% names(wonder_race_map)                   ~ unname(wonder_race_map[race_grp]),
    TRUE                                                     ~ NA_character_
  ))

dropped <- frag_race |>
  filter(is.na(race_out)) |>
  distinct(role, race_grp, hisp_grp) |>
  arrange(role, race_grp, hisp_grp)
if (nrow(dropped) > 0)
  message("Cells not used in the output (outside their file's role, or no IHME group):\n",
          paste0("  ", dropped$role, ": ", dropped$race_grp, " / ", dropped$hisp_grp, collapse = "\n"))

# Each output group must come from one input file, or strata would be counted twice
mixed <- frag_race |>
  filter(!is.na(race_out)) |>
  group_by(geoid, geolevl, age_grp, sex_grp, race_out) |>
  summarise(n_files = n_distinct(file), .groups = "drop") |>
  filter(n_files > 1)
if (nrow(mixed) > 0)
  stop(nrow(mixed), " output groups combine fragments from more than one file — ",
       "check that the input files do not overlap in stratification.")

ihd <- frag_race |>
  filter(!is.na(race_out)) |>
  mutate(race_grp = race_out) |>
  group_by(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp) |>
  summarise(
    Population  = sum(Population),
    deaths_pt   = sum(deaths_pt),
    deaths_var  = sum(deaths_var),
    deaths_min  = sum(deaths_min),
    n_imputed   = sum(status == "suppressed"),
    n_missing   = sum(status == "missing"),
    n_nopop     = sum(status == "suppressed" & no_pop(pop_lambda)),
    impute_src  = paste(sort(unique(na.omit(impute_src))), collapse = "; "),
    .groups = "drop"
  ) |>
  mutate(
    q_flag = case_when(
      is.na(Population) | Population <= 0 | n_missing > 0 | n_nopop > 0 ~ 3L, #catches cases not imputed due to 0 population
      n_imputed > 0 & deaths_min < unreliable_below                     ~ 1L,
      deaths_pt < unreliable_below                                      ~ 2L,
      TRUE                                                              ~ 0L
    ),
    mx     = if_else(q_flag == 3L, NA_real_, deaths_pt / Population),
    se_log = if_else(deaths_pt > 0, sqrt(deaths_var) / deaths_pt, NA_real_),
    # no imputed fragment: exact Poisson; imputed: log-scale CI from the summed variance
    mx_lower = case_when(q_flag == 3L    ~ NA_real_,
                         n_imputed == 0L ~ pois_lo(deaths_pt) / Population,
                         TRUE            ~ mx * exp(-1.96 * se_log)),
    mx_upper = case_when(q_flag == 3L    ~ NA_real_,
                         n_imputed == 0L ~ pois_hi(deaths_pt) / Population,
                         TRUE            ~ mx * exp(1.96 * se_log)),
    impute_src = na_if(impute_src, ""),
    otcm_nm  = otcm_nm,
    year     = yr,
    source   = "CDC Wonder",
    mx_name  = "deaths per person-year"
  )

# =============================================================================
# F. QA checks
# =============================================================================

message(sprintf("Fragments read:              %d", nrow(frag)))
message(sprintf("Output rows:                 %d", nrow(ihd)))
print(count(ihd, geolevl, q_flag))

message("Donor used for imputed fragments:")
print(frag_imp |> filter(status == "suppressed") |> count(geolevl, impute_src, sort = TRUE))

stopifnot(
  "Missing rates outside q_flag 3" = !any(is.na(ihd$mx) & ihd$q_flag != 3L),
  "CI does not contain rate"       = with(filter(ihd, q_flag != 3L),
                                          all(mx_lower <= mx + 1e-12 & mx <= mx_upper + 1e-12))
)

message("Rates (per 100k) by q_flag:")
print(ihd |> group_by(geolevl, q_flag) |>
        summarise(across(mx, list(min = min, median = median, max = max),
                         .names = "{.fn}"), .groups = "drop") |>
        mutate(across(c(min, median, max), ~ .x * 1e5)))

# =============================================================================
# G. Write output (no counts, per WONDER data use terms)
# =============================================================================

ihd_out <- ihd |>
  filter((geolevl == "state"  & geoid == ca_fips) |
         (geolevl == "county" & geoid %in% sfba_fips),
         age_grp != strata_default[["age_grp"]]) |>       # "All ages" rows: donors only
  mutate(lctn_nm = if_else(geolevl == "state", "California", unname(sfba_lookup[geoid]))) |>
  select(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp,
         otcm_nm, year, source, mx_name, mx, mx_lower, mx_upper,
         q_flag, n_imputed, impute_src)

n_county <- n_distinct(ihd_out$geoid[ihd_out$geolevl == "county"])
if (n_county != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", n_county, ".")

check_outcome(ihd_out, "CDC WONDER IHD, county + state")

message("Rows by geography, sex and race_grp:")
ihd_out |>
  count(geolevl, sex_grp, race_grp = factor(race_grp, levels = race_grps)) |>
  pivot_wider(names_from = race_grp, values_from = n, values_fill = 0) |>
  print(n = Inf)

# Every geography x sex should have all six groups, each with one row per age
# group (11) per area; a 0 here means a file is missing from `files`
gaps <- ihd_out |>
  count(geolevl, sex_grp, race_grp) |>
  complete(nesting(geolevl, sex_grp), race_grp = race_grps, fill = list(n = 0L)) |>
  filter(n == 0)
if (nrow(gaps) > 0)
  warning("No rows for: ", paste(gaps$geolevl, gaps$sex_grp, gaps$race_grp, sep = " / ", collapse = "; "),
          call. = FALSE)

write_csv(ihd_out, out_file)

message("Saved ", out_file)

# check number of imputed cells (unique age, sex, race, hisp strata) per county
frag_race |>
  filter(status == "suppressed", geolevl == "county", geoid %in% sfba_fips, !is.na(race_out)) |>
  mutate(county = unname(sfba_lookup[geoid])) |>
  count(county, race_out, sort = FALSE) |>
  tidyr::pivot_wider(names_from = race_out, values_from = n, values_fill = 0)

rm(frag_raw, frag, frag_imp, frag_race, ihd_out)
gc()
