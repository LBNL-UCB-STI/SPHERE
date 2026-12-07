# =============================================================================
# app/R/results_data.R — find and read hia_person.R outputs
#
# Layout written by hia_person.R:
#   <results>/<project>/hia_<analysis_geo>_<YYYYMMDD_HHMMSS>/
#     <reference>_vs_<test>/<source>/
#       totals.csv, by_geo.csv (analysis geography), by_tract.csv (block-group
#       and block runs), by_county.csv, ...
# A burden analysis is a comparison whose reference is "counterfactual".
# <results> is results_dir from config.R if set, otherwise "results".
# =============================================================================

results_root <- function(root) {
  rd <- if (exists("results_dir", envir = globalenv())) get("results_dir", envir = globalenv()) else "results"
  file.path(root, rd)
}

# Every hia_* folder under <results>/<project>/, newest first
find_hia_runs <- function(root) {
  base  <- results_root(root)
  empty <- data.frame(path = character(), project = character(), folder = character(),
                      geo = character(), ts = character())
  if (!dir.exists(base)) return(empty)
  pat <- "^hia_(tract|block_group|block)_(\\d{8}_\\d{6})$"
  out <- lapply(list.dirs(base, recursive = FALSE), function(p) {
    h <- list.dirs(p, recursive = FALSE)
    h <- h[grepl(pat, basename(h))]
    if (length(h) == 0) return(NULL)
    data.frame(path = h, project = basename(p), folder = basename(h),
               geo = sub(pat, "\\1", basename(h)), ts = sub(pat, "\\2", basename(h)))
  })
  d <- do.call(rbind, out)
  if (is.null(d)) return(empty)
  d[order(d$ts, decreasing = TRUE), ]
}

# Run label, e.g. census tract, 2026-12-04 16:00 (project in front if project = TRUE)
hia_run_label <- function(runs, project = TRUE) {
  lab <- sprintf("%s \u00b7 %s %s:%s", geo_word[runs$geo],
                 as.Date(substr(runs$ts, 1, 8), "%Y%m%d"), substr(runs$ts, 10, 11), substr(runs$ts, 12, 13))
  if (project) paste(runs$project, "\u00b7", lab) else lab
}

# Comparison folders "<reference>_vs_<test>"
list_comparisons <- function(hia_path) {
  d <- list.dirs(hia_path, recursive = FALSE)
  d <- d[grepl("_vs_", basename(d), fixed = TRUE)]
  if (length(d) == 0)
    return(data.frame(path = character(), folder = character(), reference = character(),
                      test = character(), analysis = character()))
  parts <- strsplit(basename(d), "_vs_", fixed = TRUE)
  ref   <- vapply(parts, `[`, character(1), 1)
  data.frame(path = d, folder = basename(d), reference = ref,
             test = vapply(parts, function(x) paste(x[-1], collapse = "_vs_"), character(1)),
             analysis = ifelse(ref == "counterfactual", "burden", "impact"))
}

list_sources <- function(cmp_path) basename(list.dirs(cmp_path, recursive = FALSE))

# Geographies available for one comparison/source folder:
# named vector file -> level
result_geos <- function(src_path, analysis_geo) {
  f <- c(by_geo = analysis_geo, by_tract = "tract", by_county = "county")
  have <- file.exists(file.path(src_path, paste0(names(f), ".csv")))
  f <- f[have]
  f[!duplicated(f)]
}

# -----------------------------------------------------------------------------
# Reading, cached per file (and modification time) for the session
# -----------------------------------------------------------------------------
.res_cache <- new.env()

read_result_csv <- function(f) {
  key <- paste(f, file.mtime(f))
  if (!is.null(.res_cache[[key]])) return(.res_cache[[key]])
  spec <- readr::spec_csv(f, guess_max = 1e5)
  # Empty leading values make readr guess logical; the outputs have no true
  # logical columns. IDs and names stay text (keeps leading zeros).
  for (v in names(spec$cols))
    if (inherits(spec$cols[[v]], "collector_logical")) spec$cols[[v]] <- readr::col_double()
  ids <- c("geoid", "tract", "county", "county_fips", "county_geoid", "block_group",
           "rate_geoid", "run_id", "pollutant", "exposure", "source", "exp_source",
           "reference", "test", "analysis", "otcm_nm", "label", "geolevl", "rate_source")
  for (v in intersect(ids, names(spec$cols))) spec$cols[[v]] <- readr::col_character()
  d <- readr::read_csv(f, col_types = spec, show_col_types = FALSE, progress = FALSE)
  # Older outputs: exposure "basePM25" / "deltaPM25" instead of pollutant "PM25"
  if (!"pollutant" %in% names(d) && "exposure" %in% names(d))
    d$pollutant <- sub("^(base|delta)", "", d$exposure)
  .res_cache[[key]] <- d
  d
}

# Standard `geoid` column at `level`, padded to full length
std_geoid <- function(d, level) {
  w  <- c(state = 2, county = 5, tract = 11, block_group = 12, block = 15)[[level]]
  id <- intersect(c("geoid", level, paste0(level, "_geoid"),
                    if (level == "county") c("county_fips", "county_geoid")), names(d))[1]
  if (is.na(id)) stop("No GEOID column in the ", level, " results (columns: ",
                      paste(head(names(d), 15), collapse = ", "), ", ...)")
  g <- as.character(d[[id]])
  n <- nchar(g)
  d$geoid <- ifelse(!is.na(g) & n < w, paste0(strrep("0", pmax(w - n, 0)), g), g)
  d
}

# Wording that depends on the outcome
case_noun  <- function(otcm) ifelse(grepl("mortality", otcm, ignore.case = TRUE), "deaths", "cases")
per_100k   <- function(otcm) ifelse(grepl("prevalence", otcm, ignore.case = TRUE),
                                    "per 100,000", "per 100,000 person-years")
