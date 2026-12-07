# =============================================================================
# compare_hia_runs.R — compare two sets of HIA results (sensitivity analysis)
#
# A is the reference, B the alternative (e.g. a different imputation method,
# minimum age, q_flags, prep or relative risks). Each side is either
#   format "hia"     a hia_person.R output folder:
#                    results/<project>/hia_<geo>_<timestamp>/
#   format "legacy"  burden outputs of the old baseline_burden_person.R
#                    (<tag>_all_scenarios_<ts>_burden_totals.csv, ...);
#                    burden comparisons only
# Everything both sides have in common is compared: comparisons (burden
# "counterfactual_vs_<scenario>" and scenario "<reference>_vs_<test>"),
# exposure sources, outcome runs (matched by run_id) and pollutants, at one
# geography (compare_geo).
#
# What it reports:
#   - what differs in the methods: each run's settings (outcome, rate source,
#     rate geography, strata, q_flags, RR key, counterfactual, n_sim) and,
#     for hia folders, hia_config.rds (prep folder, analysis geography, seed,
#     relative risks)
#   - study-area totals: medians and 95% UIs, % difference (B - A, relative
#     to |A|: for a scenario comparison with A = -1.0 and B = -1.2, -20%
#     means B shows a 20% larger decrease), UI overlap,
#     analysed population; for scenario comparisons also % change in the
#     reference burden
#   - by area: analysed population, attributable cases and rates. Areas are
#     compared on POINT estimates (y_central_pt: central RR and rates), which
#     add up across areas and have no Monte Carlo noise
#
# Outputs: <results>/<project>/sensitivity/<A>_vs_<B>_<timestamp>/
#   settings_compare.csv   run settings, A and B, with a `differs` flag
#   config_compare.csv     hia_config.rds settings (hia folders only)
#   rr_compare.csv         relative risks that differ (hia folders only)
#   totals_compare.csv     one row per comparison x source x run x pollutant
#   geo_compare.csv        one row per ... x area
#   summary_by_run.csv     area-level agreement per comparison x source x run x pollutant
#   totals_<comparison>_<pollutant>.png   A vs B totals with 95% UIs
#   rates_<comparison>_<pollutant>.png    area rates per 100,000, A vs B
#
# Run from the repo root:  source("scripts/tools/compare_hia_runs.R")
# =============================================================================

library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(stringr)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

project <- "port_elec"

# A = reference, B = alternative. For format "hia", dir = the hia_* folder,
# or NULL for the newest (B) / second newest (A) hia_* folder of the project.
run_a <- list(
  label = "Old scripts",
  format = "legacy",
  dir = "~/BREATHE/BREATHE_PROJECT/data/output/port_elec/burden_analysis",
  tag = "baseline_burden",            # legacy only: file prefix
  ts = NULL,                          # legacy only: e.g. "20261031_1215"; NULL = newest
  transport_run = "baseline"          # legacy only
)
# run_a <- list(label = "County imputation", format = "hia",
#               dir = "results/port_elec/hia_tract_20261204_154500")
run_b <- list(
  label = "hia_person.R",
  format = "hia",
  dir = NULL
)

compare_geo <- "tract"   # "tract", "county", or the runs' analysis geography ("block_group", "block")

# What to compare: NULL = everything present in both
comparisons_to_compare <- NULL   # folder names, e.g. "counterfactual_vs_baseline", "baseline_vs_BF-1EP"
sources_to_compare     <- NULL   # e.g. c("PortRelated", "NonPort", "Passenger")
runs_to_compare        <- NULL   # e.g. c("run_01", "run_02")
pollutants             <- NULL   # e.g. c("PM25", "NO2", "BC")

# An area is flagged when its attributable cases differ by more than
# flag_pct %, counting only areas with at least flag_min_y cases in A (tiny
# numbers give large % differences)
flag_pct   <- 10
flag_min_y <- 0.01

make_plots <- requireNamespace("ggplot2", quietly = TRUE)

cfg <- load_project(project)

# =============================================================================
# B. Reading helpers
# =============================================================================

geo_width <- c(state = 2, county = 5, tract = 11, block_group = 12, block = 15)
stopifnot(compare_geo %in% names(geo_width))
w_geo <- geo_width[[compare_geo]]

# Outputs have no true logical columns (empty leading values make readr guess
# logical); IDs and names stay text so GEOIDs keep their leading zeros
read_output <- function(f) {
  if (!file.exists(f)) stop("Not found: ", f)
  spec <- spec_csv(f, guess_max = 1e5)
  for (v in names(spec$cols))
    if (inherits(spec$cols[[v]], "collector_logical")) spec$cols[[v]] <- col_double()
  ids <- c("geoid", "tract", "county", "rate_geoid", "run_id", "pollutant", "exposure",
           "source", "rate_source", "otcm_nm", "geolevl", "reference", "test", "analysis",
           "comparison", "scenario", "transport_run", "q_flags", "strata_used", "rr_key")
  for (v in intersect(ids, names(spec$cols))) spec$cols[[v]] <- col_character()
  d <- read_csv(f, col_types = spec, show_col_types = FALSE, progress = FALSE)
  if (nrow(problems(d)) > 0)
    warning(basename(f), ": ", nrow(problems(d)), " values could not be read.", call. = FALSE)
  d
}

# Areas finer than compare_geo: sum the additive columns (P, point estimates)
# to compare_geo by GEOID prefix. Medians and UIs don't add up, so they are
# dropped; the rate is then the point-estimate rate.
to_compare_geo <- function(d, side) {
  d$geoid <- as.character(d$geoid)
  n <- nchar(d$geoid)
  if (all(n == w_geo, na.rm = TRUE)) return(d)
  if (any(n < w_geo, na.rm = TRUE))
    stop(side, ": results are coarser than ", compare_geo, "; choose a coarser compare_geo.")
  message("  ", side, ": summing ", n[1], "-character areas to ", compare_geo,
          " (point estimates and P only)")
  d |>
    mutate(geoid = substr(geoid, 1, w_geo)) |>
    group_by(across(any_of(c("comparison", "exp_source", "run_id", "pollutant", "otcm_nm", "geoid")))) |>
    summarise(P = sum(P, na.rm = TRUE), y_central_pt = sum(y_central_pt, na.rm = TRUE),
              .groups = "drop") |>
    mutate(rate_per_100k = 1e5 * y_central_pt / P)
}

# ---- hia_person.R folders ----------------------------------------------------
hia_folders <- function() {
  dirs <- list.dirs(cfg$paths$results, recursive = FALSE)
  dirs <- dirs[grepl("^hia_(tract|block_group|block)_\\d{8}_\\d{6}$", basename(dirs))]
  if (length(dirs) == 0) stop("No hia_* folders in ", cfg$paths$results)
  dirs[order(sub("^hia_.*_(\\d{8}_\\d{6})$", "\\1", basename(dirs)), decreasing = TRUE)]
}

read_hia <- function(spec, side) {
  dir <- spec$dir
  if (is.null(dir)) {
    f <- hia_folders()
    k <- if (side == "B") 1 else 2
    if (length(f) < k) stop(side, ": no hia_* folder to use; set its dir.")
    dir <- f[k]
  }
  if (!dir.exists(dir)) stop(side, ": folder not found: ", dir)
  ageo <- sub("^hia_(tract|block_group|block)_.*$", "\\1", basename(dir))
  message(side, " (", spec$label, "): ", dir)

  comps <- basename(list.dirs(dir, recursive = FALSE))
  comps <- comps[grepl("_vs_", comps, fixed = TRUE)]

  # File for compare_geo: by_geo at the analysis geography, by_tract /
  # by_county otherwise; else by_geo summed to compare_geo
  stem <- if (compare_geo == ageo) "by_geo" else
    c(tract = "by_tract", county = "by_county")[compare_geo]
  if (is.na(stem)) stop(side, ": no ", compare_geo, " results in a ", ageo, " run.")

  read_part <- function(part) {
    map_dfr(comps, function(cmp) {
      srcs <- basename(list.dirs(file.path(dir, cmp), recursive = FALSE))
      map_dfr(srcs, function(src) {
        f <- file.path(dir, cmp, src, paste0(part, ".csv"))
        if (part != "totals" && !file.exists(f)) f <- file.path(dir, cmp, src, "by_geo.csv")
        if (!file.exists(f)) return(NULL)
        read_output(f) |>
          select(-any_of(c("comparison", "source"))) |>      # taken from the folders
          mutate(comparison = cmp, exp_source = src, .before = 1)
      })
    })
  }
  geo <- read_part(stem)
  if (!"geoid" %in% names(geo)) {
    id <- intersect(c(compare_geo, "tract", "county"), names(geo))[1]
    if (is.na(id)) stop(side, ": no GEOID column in the ", stem, " files.")
    geo$geoid <- geo[[id]]
  }
  tot <- read_part("totals")
  conf_f <- file.path(dir, "hia_config.rds")
  list(label = spec$label, where = dir, analysis_geo = ageo,
       geo = to_compare_geo(geo, side), tot = tot,
       config = if (file.exists(conf_f)) readRDS(conf_f) else NULL)
}

# ---- Old baseline_burden_person.R outputs ------------------------------------
# Columns -> hia_person.R names: scenario (exposure source) -> exp_source,
# source (baseline-rate source) -> rate_source, exposure basePM25 ->
# pollutant PM25, paf_pct -> pct_of_cases, tract -> geoid
read_legacy <- function(spec, side) {
  dir <- spec$dir; tag <- spec$tag; trun <- spec$transport_run
  ts  <- spec$ts
  if (is.null(ts)) {
    pat <- paste0("^", tag, "_.+_(\\d{8}_\\d{4})_burden_totals\\.csv$")
    f   <- list.files(dir, pattern = pat)
    if (length(f) == 0) stop(side, ": no ", tag, "_*_burden_totals.csv files in ", dir)
    ts <- max(str_match(f, pat)[, 2])
  }
  message(side, " (", spec$label, "): ", dir, "/", tag, "_..._", ts, " (legacy)")

  std <- function(d, src = NULL) {
    d <- rename(d, any_of(c(rate_source = "source", pct_of_cases = "paf_pct", geoid = "tract")))
    if ("scenario" %in% names(d)) d <- rename(d, exp_source = scenario) else d$exp_source <- src
    if (!"pollutant" %in% names(d)) d$pollutant <- sub("^base", "", d$exposure)
    if ("transport_run" %in% names(d)) d <- filter(d, transport_run == trun)
    mutate(d, comparison = paste0("counterfactual_vs_", trun), .before = 1)
  }
  file_of <- function(part, stem) file.path(dir, paste0(tag, "_", part, "_", ts, "_", stem, ".csv"))
  read_stem <- function(stem) {
    f_all <- file_of("all_scenarios", stem)
    if (file.exists(f_all)) return(std(read_output(f_all)))
    pat <- paste0("^", tag, "_(.+)_", trun, "_", ts, "_", stem, "\\.csv$")
    f   <- list.files(dir, pattern = pat)
    if (length(f) == 0) return(NULL)
    map_dfr(f, function(x) std(read_output(file.path(dir, x)), str_match(x, pat)[, 2]))
  }
  tot <- read_stem("burden_totals")
  if (is.null(tot)) stop(side, ": old totals not found for timestamp ", ts)
  geo <- if (compare_geo == "tract") read_stem("burden_by_tract") else NULL
  if (is.null(geo)) geo <- read_stem("burden_by_geo")
  if (is.null(geo)) stop(side, ": no old burden_by_tract / burden_by_geo files for timestamp ", ts)
  list(label = spec$label, where = paste0(dir, "/", tag, "_", ts), analysis_geo = NA_character_,
       geo = to_compare_geo(geo, side), tot = tot, config = NULL)
}

read_side <- function(spec, side)
  switch(spec$format, hia = read_hia(spec, side), legacy = read_legacy(spec, side),
         stop(side, ": format must be \"hia\" or \"legacy\"."))

A <- read_side(run_a, "A")
B <- read_side(run_b, "B")

slug <- function(x) gsub("[^A-Za-z0-9]+", "-", x)
out_dir <- file.path(cfg$paths$results, "sensitivity",
                     paste0(slug(A$label), "_vs_", slug(B$label), "_", format(Sys.time(), "%Y%m%d_%H%M%S")))

# =============================================================================
# C. What both sides have
# =============================================================================

common <- function(x, want, what) {
  a <- unique(A$tot[[x]]); b <- unique(B$tot[[x]])
  if (length(setdiff(a, b))) message("Not compared (", what, " only in A): ", paste(setdiff(a, b), collapse = ", "))
  if (length(setdiff(b, a))) message("Not compared (", what, " only in B): ", paste(setdiff(b, a), collapse = ", "))
  out <- intersect(a, b)
  if (!is.null(want)) out <- intersect(out, want)
  if (length(out) == 0) stop("No ", what, " in common between A and B.")
  out
}
comps_c <- common("comparison", comparisons_to_compare, "comparisons")
srcs_c  <- common("exp_source", sources_to_compare, "sources")
runs_c  <- common("run_id", runs_to_compare, "runs")
pols_c  <- common("pollutant", pollutants, "pollutants")

keep <- function(d) filter(d, comparison %in% comps_c, exp_source %in% srcs_c,
                           run_id %in% runs_c, pollutant %in% pols_c)
A$tot <- keep(A$tot); B$tot <- keep(B$tot); A$geo <- keep(A$geo); B$geo <- keep(B$geo)

keys <- c("comparison", "exp_source", "run_id", "pollutant")

# =============================================================================
# D. What differs in the methods
# =============================================================================

# Run settings, from the totals (one row per run)
setting_cols <- c("otcm_nm", "rate_source", "geolevl", "strata_used", "q_flags", "rr_key",
                  "counterfactual", "n_sim", "analysis_geo")
run_settings <- function(side) {
  d <- side$tot
  for (v in setting_cols) if (!v %in% names(d)) d[[v]] <- NA
  d |>
    select(run_id, pollutant, all_of(setting_cols)) |>
    mutate(across(everything(), as.character)) |>
    distinct(run_id, pollutant, .keep_all = TRUE)
}
settings_compare <- full_join(run_settings(A), run_settings(B), by = c("run_id", "pollutant"),
                              suffix = c("_a", "_b")) |>
  pivot_longer(-c(run_id, pollutant), names_to = c("setting", ".value"),
               names_pattern = "^(.*)_(a|b)$") |>
  mutate(differs     = !is.na(a) & !is.na(b) & a != b,     # recorded on both sides, different
         one_side    = is.na(a) != is.na(b)) |>           # recorded on one side only
  filter(!(is.na(a) & is.na(b))) |>
  arrange(run_id, pollutant, setting)

# hia_config.rds (hia folders only)
config_compare <- NULL
rr_compare     <- NULL
if (!is.null(A$config) && !is.null(B$config)) {
  show <- function(x) if (is.null(x)) NA_character_ else
    paste(format(unlist(x)), collapse = ", ")
  items <- c("prep_dir", "analysis_geo", "n_sim", "seed", "rr_keys", "counterfactuals")
  config_compare <- tibble(
    setting = items,
    a = vapply(items, function(i) show(A$config[[i]]), ""),
    b = vapply(items, function(i) show(B$config[[i]]), "")
  ) |> mutate(differs = (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
  if (!is.null(A$config$rr_table) && !is.null(B$config$rr_table)) {
    rk <- intersect(c("exposure", "otcm_nm"), names(A$config$rr_table))
    rv <- intersect(c("rr_central", "rr_lower", "rr_upper", "increment"), names(A$config$rr_table))
    rr_compare <- full_join(A$config$rr_table[, c(rk, rv)], B$config$rr_table[, c(rk, rv)],
                            by = rk, suffix = c("_a", "_b"))
    same <- Reduce(`&`, lapply(rv, function(v) {
      x <- rr_compare[[paste0(v, "_a")]]; y <- rr_compare[[paste0(v, "_b")]]
      (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & abs(x - y) < 1e-12)
    }))
    rr_compare <- as_tibble(rr_compare[!same, ])
  }
}

# =============================================================================
# E. Totals
# =============================================================================

tot_vals <- c("P", "y_central_pt", "y_central", "y_lower", "y_upper", "pct_of_cases",
              "pct_change_attrib", "pct_change_attrib_lower", "pct_change_attrib_upper")
tot_side <- function(side, sfx) {
  side$tot |>
    select(all_of(keys), any_of(c("otcm_nm", tot_vals))) |>
    distinct(across(all_of(keys)), .keep_all = TRUE) |>
    rename_with(~ paste0(.x, sfx), -all_of(keys))
}
totals_compare <- full_join(tot_side(A, "_a"), tot_side(B, "_b"), by = keys) |>
  mutate(
    otcm_nm     = coalesce(otcm_nm_b, otcm_nm_a),
    diff        = y_central_b - y_central_a,
    pct_diff    = 100 * diff / abs(y_central_a),
    pt_pct_diff = 100 * (y_central_pt_b - y_central_pt_a) / abs(y_central_pt_a),
    P_pct_diff  = 100 * (P_b - P_a) / P_a,
    ui_overlap  = pmin(y_lower_b, y_upper_b) <= pmax(y_lower_a, y_upper_a) &
      pmin(y_lower_a, y_upper_a) <= pmax(y_lower_b, y_upper_b),
    b_in_a_ui   = y_central_b >= pmin(y_lower_a, y_upper_a) & y_central_b <= pmax(y_lower_a, y_upper_a)
  ) |>
  select(all_of(keys), otcm_nm, starts_with("P_"), starts_with("y_central_"), starts_with("y_lower_"),
         starts_with("y_upper_"), diff, pct_diff, pt_pct_diff, P_pct_diff, ui_overlap, b_in_a_ui,
         everything(), -any_of(c("otcm_nm_a", "otcm_nm_b"))) |>
  arrange(comparison, pollutant, run_id, exp_source)

# =============================================================================
# F. Areas
# =============================================================================

geo_vals <- c("P", "delta_x_mean", "y_central_pt", "y_central", "y_lower", "y_upper", "rate_per_100k")
geo_side <- function(side, sfx) {
  side$geo |>
    select(all_of(keys), geoid, any_of(geo_vals)) |>
    rename_with(~ paste0(.x, sfx), -all_of(c(keys, "geoid")))
}
geo_compare <- full_join(geo_side(A, "_a"), geo_side(B, "_b"), by = c(keys, "geoid")) |>
  mutate(
    in_a      = !is.na(P_a),
    in_b      = !is.na(P_b),
    P_diff    = P_b - P_a,
    y_pt_diff = y_central_pt_b - y_central_pt_a,
    y_pt_pct  = 100 * y_pt_diff / abs(y_central_pt_a),
    # Point-estimate rates (y_central_pt / P): same basis on both sides, no MC noise
    rate_pt_a = 1e5 * y_central_pt_a / P_a,
    rate_pt_b = 1e5 * y_central_pt_b / P_b,
    rate_pt_diff = rate_pt_b - rate_pt_a,
    flagged   = in_a & in_b & abs(y_central_pt_a) >= flag_min_y & abs(y_pt_pct) > flag_pct
  ) |>
  arrange(comparison, pollutant, run_id, exp_source, geoid)

summary_by_run <- geo_compare |>
  group_by(across(all_of(keys))) |>
  summarise(
    n_areas_both      = sum(in_a & in_b),
    n_only_a          = sum(in_a & !in_b),
    n_only_b          = sum(!in_a & in_b),
    n_P_differs       = sum(in_a & in_b & abs(P_diff) > 0.5, na.rm = TRUE),
    r_rate            = suppressWarnings(cor(rate_pt_a, rate_pt_b, use = "complete.obs")),
    rho_rate          = suppressWarnings(cor(rate_pt_a, rate_pt_b, use = "complete.obs", method = "spearman")),
    median_ratio_y_pt = median((y_central_pt_b / y_central_pt_a)[in_a & in_b &
                                                                   abs(y_central_pt_a) >= flag_min_y], na.rm = TRUE),
    median_abs_pct    = median(abs(y_pt_pct)[in_a & in_b & abs(y_central_pt_a) >= flag_min_y], na.rm = TRUE),
    n_flagged         = sum(flagged, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(select(totals_compare, all_of(keys), otcm_nm, pct_diff_total = pct_diff, P_pct_diff),
            by = keys) |>
  relocate(otcm_nm, .after = run_id)

# =============================================================================
# G. Write and report
# =============================================================================

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c(paste("A:", A$label, "-", A$where), paste("B:", B$label, "-", B$where),
             paste("compare_geo:", compare_geo)), file.path(out_dir, "runs_compared.txt"))
write_csv(settings_compare, file.path(out_dir, "settings_compare.csv"))
if (!is.null(config_compare)) write_csv(config_compare, file.path(out_dir, "config_compare.csv"))
if (!is.null(rr_compare))     write_csv(rr_compare,     file.path(out_dir, "rr_compare.csv"))
write_csv(totals_compare, file.path(out_dir, "totals_compare.csv"))
write_csv(geo_compare,    file.path(out_dir, "geo_compare.csv"))
write_csv(summary_by_run, file.path(out_dir, "summary_by_run.csv"))

message("\n== Method differences: run settings (A vs B) ==")
d_set <- filter(settings_compare, differs)
if (nrow(d_set) == 0) message("None.") else
  print(d_set |> distinct(run_id, setting, a, b), n = Inf, width = Inf)
one <- unique(settings_compare$setting[settings_compare$one_side])
if (length(one)) message("Recorded by only one side (not compared): ", paste(one, collapse = ", "))
if (!is.null(config_compare)) {
  message("\n== Method differences: hia_config.rds ==")
  if (!any(config_compare$differs)) message("None.") else
    print(filter(config_compare, differs), n = Inf, width = Inf)
  if (!is.null(rr_compare) && nrow(rr_compare) > 0) {
    message("Relative risks that differ:")
    print(rr_compare, n = Inf, width = Inf)
  }
}

message("\n== Study-area totals (median, 95% UI): A = ", A$label, ", B = ", B$label, " ==")
totals_compare |>
  transmute(comparison, source = exp_source, run_id, pollutant,
            A = sprintf("%.2f (%.2f, %.2f)", y_central_a, y_lower_a, y_upper_a),
            B = sprintf("%.2f (%.2f, %.2f)", y_central_b, y_lower_b, y_upper_b),
            pct_diff = round(pct_diff, 1), P_pct_diff = round(P_pct_diff, 1), ui_overlap) |>
  print(n = Inf, width = Inf)

message("\n== Agreement by ", compare_geo, " ==")
summary_by_run |>
  mutate(across(where(is.double), ~ round(.x, 3))) |>
  print(n = Inf, width = Inf)

# =============================================================================
# H. Plots
# =============================================================================

if (make_plots) {
  library(ggplot2)
  lab <- function(x, l) unname(ifelse(x %in% names(l), l[x], x))
  src_lbl  <- function(x) lab(x, cfg$source_labels)
  scen_lbl <- function(x) lab(x, if (!is.null(cfg$scenario_labels)) cfg$scenario_labels else character(0))
  pol_lbl  <- function(x) lab(x, if (exists("pollutant_labels")) pollutant_labels else character(0))
  cmp_lbl  <- function(cmp) {
    p <- str_split_fixed(cmp, "_vs_", 2)
    ifelse(p[, 1] == "counterfactual", paste0("Burden: ", scen_lbl(p[, 2])),
           paste0(scen_lbl(p[, 2]), " vs ", scen_lbl(p[, 1])))
  }
  side_cols <- setNames(c("grey65", "#67000d"), c(A$label, B$label))
  geo_word  <- c(county = "County", tract = "Tract", block_group = "Block-group", block = "Block")

  for (cmp in comps_c) for (pol in pols_c) {
    tag <- paste0(slug(cmp), "_", pol)
    is_burden <- startsWith(cmp, "counterfactual_vs_")
    what <- if (is_burden) "cases attributable to" else "change in cases attributable to"

    tt <- totals_compare |>
      filter(comparison == cmp, pollutant == pol) |>
      select(exp_source, run_id, otcm_nm, matches("^y_(central|lower|upper)_(a|b)$")) |>
      pivot_longer(-c(exp_source, run_id, otcm_nm), names_to = c(".value", "side"),
                   names_pattern = "^(y_central|y_lower|y_upper)_(a|b)$") |>
      mutate(side  = factor(ifelse(side == "a", A$label, B$label), c(A$label, B$label)),
             panel = paste0(run_id, ": ", otcm_nm), src = src_lbl(exp_source))
    if (nrow(tt) > 0) {
      p <- ggplot(tt, aes(src, y_central, fill = side)) +
        geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
        geom_col(position = position_dodge(0.8), width = 0.75) +
        geom_errorbar(aes(ymin = y_lower, ymax = y_upper), position = position_dodge(0.8),
                      width = 0.25, linewidth = 0.4) +
        facet_wrap(~ panel, scales = "free_y", ncol = 3, labeller = label_wrap_gen(45)) +
        scale_fill_manual(values = side_cols) +
        labs(title = paste0(cmp_lbl(cmp), ": ", what, " ", pol_lbl(pol)),
             subtitle = "Study-area totals, Monte Carlo median and 95% UI",
             x = NULL, y = if (is_burden) "Attributable cases" else "Change in attributable cases",
             fill = NULL) +
        theme_bw(base_size = 11) +
        theme(legend.position = "top", strip.text = element_text(size = 9))
      ggsave(file.path(out_dir, paste0("totals_", tag, ".png")), p,
             width = 11, height = 2.8 * ceiling(n_distinct(tt$panel) / 3) + 1.2, dpi = 200)
    }

    gg <- geo_compare |>
      filter(comparison == cmp, pollutant == pol, in_a, in_b) |>
      left_join(distinct(totals_compare, run_id, otcm_nm), by = "run_id") |>
      mutate(panel = paste0(run_id, ": ", otcm_nm), src = src_lbl(exp_source))
    if (nrow(gg) > 0) {
      p <- ggplot(gg, aes(rate_pt_a, rate_pt_b)) +
        geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
        geom_point(aes(colour = flagged), size = 0.6, alpha = 0.6) +
        facet_grid(panel ~ src, scales = "free", labeller = labeller(panel = label_wrap_gen(22))) +
        scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "#cb181d"),
                            labels = c(`FALSE` = "Within threshold",
                                       `TRUE` = paste0("Differs by > ", flag_pct, "%"))) +
        labs(title = paste0(cmp_lbl(cmp), ": ", tolower(geo_word[[compare_geo]]),
                            " rates of ", what, " ", pol_lbl(pol)),
             subtitle = "Cases per 100,000 analysed residents (point estimates); dashed line = equal",
             x = A$label, y = B$label, colour = NULL) +
        theme_bw(base_size = 10) +
        theme(legend.position = "top", strip.text.y = element_text(size = 7, angle = 0))
      ggsave(file.path(out_dir, paste0("rates_", tag, ".png")), p,
             width = 10, height = 1.9 * n_distinct(gg$panel) + 1.5, dpi = 200, limitsize = FALSE)
    }
  }
}

message("\nWritten to ", out_dir)
