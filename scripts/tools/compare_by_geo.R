# =============================================================================
# compare_by_geo.R
# Compares a by_geo output of hia_person.R (new) with a burden_by_geo output
# of baseline_burden_person.R (old), geography by geography.
#
# - Columns are harmonised (old exposure "basePM25" -> pollutant "PM25",
#   paf_pct -> pct_of_cases).
# - If the two files are at different geographies (e.g. new = tract,
#   old = block), the finer one is summed to the coarser one by GEOID prefix.
#   Only point estimates (P, y_central_pt) are summed: Monte Carlo medians and
#   intervals are not additive, so they are compared only when no aggregation
#   was needed and a single new source is used.
# - Several new sources can be summed (e.g. PortRelated + NonPort + Passenger
#   to stand in for the old road_total). Burden is not exactly additive across
#   sources (1 - exp(-bx) is concave), so expect the sum to be slightly larger
#   than a burden computed from summed concentrations.
#
# Outputs (next to the new files, in compare/):
#   compare_by_geo.csv          one row per run x pollutant x geoid
#   compare_by_geo_summary.csv  one row per run x pollutant
#   compare_by_geo_scatter.png  if ggplot2 is installed
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(purrr)

# =============================================================================
# A. Settings
# =============================================================================

# New: one or more by_geo.csv files from hia_person.R (one per source).
# More than one file = the sources are summed.
new_files <- c(
  "results/port_elec/hia_tract_YYYYMMDD_HHMMSS/counterfactual_vs_baseline/PortRelated/by_geo.csv",
  "results/port_elec/hia_tract_YYYYMMDD_HHMMSS/counterfactual_vs_baseline/NonPort/by_geo.csv",
  "results/port_elec/hia_tract_YYYYMMDD_HHMMSS/counterfactual_vs_baseline/Passenger/by_geo.csv"
)

# Old: burden_by_geo.csv from baseline_burden_person.R
old_file <- "data/output/port_elec/burden_analysis/baseline_person_block_road_total_baseline_20261120_1154_burden_by_geo.csv"

out_dir <- file.path(dirname(dirname(dirname(new_files[1]))), "compare")

# =============================================================================
# B. Read and harmonise
# =============================================================================

read_geo_csv <- function(f) {
  if (!file.exists(f)) stop("File not found: ", f)
  read_csv(f, col_types = cols(geoid = col_character(), .default = col_guess()),
           show_col_types = FALSE)   # geoid as text, or leading zeros are lost
}

new_raw <- map_dfr(new_files, read_geo_csv)
old_raw <- read_geo_csv(old_file)

new <- new_raw %>%
  transmute(run_id, pollutant, source, geoid, P,
            y_pt = y_central_pt, y_med = y_central, y_lo = y_lower, y_hi = y_upper,
            paf = pct_of_cases)

old <- old_raw %>%
  transmute(run_id, pollutant = sub("^base", "", exposure), geoid, P,
            y_pt = y_central_pt, y_med = y_central, y_lo = y_lower, y_hi = y_upper,
            paf = paf_pct)

new_sources <- unique(new$source)
message("New sources: ", paste(new_sources, collapse = ", "),
        if (length(new_sources) > 1) "  (summed — approximately additive only)" else "")

# ---- B1. Sum new sources per geoid (P is the same persons in every source) ----
if (length(new_sources) > 1) {
  n_src <- new %>% count(run_id, pollutant, geoid) %>% filter(n != length(new_sources))
  if (nrow(n_src) > 0)
    warning(nrow(n_src), " run x pollutant x geoid rows are missing from some sources.",
            call. = FALSE)
  new <- new %>%
    group_by(run_id, pollutant, geoid) %>%
    summarise(P = max(P), y_pt = sum(y_pt), .groups = "drop") %>%
    mutate(y_med = NA_real_, y_lo = NA_real_, y_hi = NA_real_, paf = NA_real_)
}

# ---- B2. Bring both to the coarser geography --------------------------------
len_new <- unique(nchar(new$geoid))
len_old <- unique(nchar(old$geoid))
if (length(len_new) != 1 || length(len_old) != 1)
  stop("Each file must use one geography (GEOIDs of one length).")
cmp_len <- min(len_new, len_old)
geo_name <- c(`2` = "state", `5` = "county", `11` = "tract", `12` = "block group",
              `15` = "block")[[as.character(cmp_len)]]
message(sprintf("New geoids: %d chars | old: %d chars | compared at: %s",
                len_new, len_old, geo_name))

to_level <- function(d, len) {
  if (unique(nchar(d$geoid)) == len) return(d)
  d %>%
    mutate(geoid = substr(geoid, 1, len)) %>%
    group_by(run_id, pollutant, geoid) %>%
    summarise(P = sum(P), y_pt = sum(y_pt), .groups = "drop") %>%
    mutate(y_med = NA_real_, y_lo = NA_real_, y_hi = NA_real_, paf = NA_real_)
}
new <- to_level(new, cmp_len)
old <- to_level(old, cmp_len)

ui_comparable <- len_new == len_old && length(new_sources) == 1
if (!ui_comparable)
  message("Only point estimates (P, y_central_pt) are compared: medians and intervals ",
          "are not additive across geographies or sources.")

# =============================================================================
# C. Join and compare
# =============================================================================

pct <- function(a, b) ifelse(!is.na(b) & b != 0, 100 * (a - b) / abs(b), NA_real_)

cmp <- full_join(new, old, by = c("run_id", "pollutant", "geoid"), suffix = c("_new", "_old")) %>%
  mutate(
    in_both       = !is.na(y_pt_new) & !is.na(y_pt_old),
    P_diff        = P_new - P_old,
    y_pt_diff     = y_pt_new - y_pt_old,
    y_pt_pct_diff = pct(y_pt_new, y_pt_old),
    y_med_pct_diff = pct(y_med_new, y_med_old),
    paf_diff      = paf_new - paf_old
  ) %>%
  arrange(run_id, pollutant, geoid)

summary_tbl <- cmp %>%
  group_by(run_id, pollutant) %>%
  summarise(
    n_geo_both        = sum(in_both),
    n_geo_new_only    = sum(is.na(y_pt_old)),
    n_geo_old_only    = sum(is.na(y_pt_new)),
    P_new             = sum(P_new, na.rm = TRUE),
    P_old             = sum(P_old, na.rm = TRUE),
    n_geo_P_differs   = sum(in_both & P_diff != 0),
    y_pt_new          = sum(y_pt_new, na.rm = TRUE),
    y_pt_old          = sum(y_pt_old, na.rm = TRUE),
    pct_diff_total    = pct(y_pt_new, y_pt_old),
    cor_y_pt          = if (sum(in_both) > 2) cor(y_pt_new[in_both], y_pt_old[in_both]) else NA_real_,
    median_abs_pct    = median(abs(y_pt_pct_diff[in_both]), na.rm = TRUE),
    p95_abs_pct       = quantile(abs(y_pt_pct_diff[in_both]), 0.95, na.rm = TRUE, names = FALSE),
    max_abs_pct       = suppressWarnings(max(abs(y_pt_pct_diff[in_both]), na.rm = TRUE)),
    median_abs_paf_diff = if (ui_comparable) median(abs(paf_diff[in_both]), na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

# =============================================================================
# D. Report and write
# =============================================================================

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(cmp,         file.path(out_dir, "compare_by_geo.csv"))
write_csv(summary_tbl, file.path(out_dir, "compare_by_geo_summary.csv"))

message(sprintf("\n=== New vs old by run x pollutant (compared at %s level) ===", geo_name))
print(summary_tbl, n = Inf, width = Inf)

message("\n=== 10 largest differences (|% diff| in y_central_pt, persons >= 100) ===")
print(cmp %>%
        filter(in_both, P_old >= 100) %>%
        arrange(desc(abs(y_pt_pct_diff))) %>%
        select(run_id, pollutant, geoid, P_new, P_old, y_pt_new, y_pt_old, y_pt_pct_diff) %>%
        head(10),
      width = Inf)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  p <- ggplot(filter(cmp, in_both), aes(y_pt_old, y_pt_new)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60") +
    geom_point(alpha = 0.4, size = 0.8) +
    facet_wrap(~ paste(run_id, pollutant), scales = "free") +
    labs(x = "Old: y_central_pt", y = "New: y_central_pt",
         title = sprintf("Attributable cases by %s: new vs old", geo_name)) +
    theme_minimal()
  ggsave(file.path(out_dir, "compare_by_geo_scatter.png"), p, width = 10, height = 7, dpi = 150)
}

message("\nWritten to ", out_dir)
