# =============================================================================
# app/R/setup.R — find the repo, source config.R, load shared app data
#
# Shiny sources every file in app/R/ before app.R, in alphabetical order.
# This file only defines functions; app.R calls them once at startup.
# =============================================================================

# Repo root: the folder above app/ (shiny::runApp("app") sets the working
# directory to app/). Override with the environment variable BREATHE_ROOT.
find_repo_root <- function() {
  root <- Sys.getenv("BREATHE_ROOT", unset = "")
  if (root == "") {
    cand <- c(normalizePath("..", mustWork = FALSE), normalizePath(".", mustWork = FALSE))
    root <- cand[file.exists(file.path(cand, "config.R"))][1]
  }
  if (is.na(root) || !file.exists(file.path(root, "config.R")))
    stop("Can't find config.R. Run the app from the repo with shiny::runApp(\"app\"), ",
         "or set BREATHE_ROOT to the repo folder.")
  normalizePath(root)
}

# Run code with the repo root as working directory (config.R and R/geo.R use
# paths relative to the root).
in_root <- function(root, expr) {
  old <- setwd(root)
  on.exit(setwd(old), add = TRUE)
  force(expr)
}

# Source config.R into the global environment, as the pipeline scripts do, so
# the helpers in R/geo.R see its settings.
load_config <- function(root) {
  in_root(root, source("config.R", local = globalenv()))
  needed <- c("baseline_outcomes_file", "load_sfba_geo", "race_grps", "sex_codes",
              "sfba_lookup", "ca_fips")
  miss <- needed[!vapply(needed, exists, logical(1))]
  if (length(miss) > 0)
    stop("config.R didn't define: ", paste(miss, collapse = ", "),
         ". Is the app in the breathe-hia repo?")
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
# Map geometry
# -----------------------------------------------------------------------------
# geo$get(level), level one of "state", "county", "tract", "block_group",
# "block": polygons in WGS84 for leaflet, loaded on first use and kept for the
# session. "state" is the SFBA counties dissolved into one outline: a state
# rate applies to everyone in the study area.
#
# County, tract and block-group shapes are the EXACT TIGER/Line polygons
# (R/geo.R, map = FALSE) clipped to a land outline. The land outline is the
# water-erased counties_map layer with channels narrower than 2 x close_m
# filled in (a morphological closing: buffer out, then back in). So the bay,
# estuary and harbours stay cut out, but creeks and ponds along unit
# boundaries no longer leave gaps between neighbouring units, as they do in
# the water-erased *_map layers. Blocks use the blocks_map layer as is.
#
# Built shapes are cached in data/processed/app_cache/ (not in git) and
# rebuilt when the boundary GeoPackage changes. Polygons are not simplified:
# simplifying each polygon on its own opens gaps between neighbours.
# All geometry work is in California Albers (EPSG 3310, metres): GEOS, not s2.
# A notification in the app; a message when there is no session (e.g. tests)
notify <- function(msg, ...) {
  if (is.null(shiny::getDefaultReactiveDomain())) message(msg)
  else shiny::showNotification(msg, ...)
}

make_geo_store <- function(root, close_m = 100) {
  cache     <- new.env()
  cache_dir <- file.path(root, "data", "processed", "app_cache")

  # One MULTIPOLYGON per GEOID: polygon parts only (st_make_valid() and
  # st_intersection() can add stray lines or points, which leaflet can't
  # draw), pieces rejoined
  clean <- function(x) {
    x <- sf::st_make_valid(sf::st_transform(x, 3310))
    if (any(sf::st_geometry_type(x) == "GEOMETRYCOLLECTION"))
      x <- sf::st_collection_extract(x, "POLYGON", warn = FALSE)
    x <- x[!sf::st_is_empty(x), ]
    if (anyDuplicated(x$geoid))
      x <- x |>
        dplyr::group_by(geoid, place) |>
        dplyr::summarise(.groups = "drop")
    sf::st_cast(x, "MULTIPOLYGON")
  }

  # Cached on disk, keyed by the boundary file's modification time
  boundary_stamp <- function() {
    f <- if (exists("sfba_blocks_file", envir = globalenv()))
      file.path(root, get("sfba_blocks_file", envir = globalenv())) else ""
    if (identical(get0("geo_source", envir = globalenv()), "local") && file.exists(f))
      format(file.mtime(f), "%Y%m%d%H%M%S") else "tigris"
  }
  disk_cached <- function(name, build) {
    f <- file.path(cache_dir, sprintf("%s_%s.rds", name, boundary_stamp()))
    if (file.exists(f)) return(readRDS(f))
    x <- build()
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    old <- list.files(cache_dir, pattern = paste0("^", name, "_.*\\.rds$"), full.names = TRUE)
    unlink(old)
    saveRDS(x, f)
    x
  }

  land_mask <- function() {
    if (is.null(cache$mask))
      cache$mask <- disk_cached(sprintf("land_mask_close%dm", close_m), function() {
        m <- in_root(root, load_sfba_geo("county", map = TRUE)) |>
          sf::st_transform(3310) |>
          sf::st_make_valid() |>
          sf::st_union()
        sf::st_make_valid(sf::st_buffer(sf::st_buffer(m, close_m), -close_m))
      })
    cache$mask
  }

  load_level <- function(level) {
    if (level == "state") {
      cty <- sf::st_transform(get_level("county"), 3310)
      x <- sf::st_sf(geoid = ca_fips, place = "California (state rate, SFBA shown)",
                     geometry = sf::st_union(cty)) |>
        sf::st_cast("MULTIPOLYGON")
      return(sf::st_transform(x, 4326))
    }
    if (level == "block") {
      raw <- in_root(root, load_sfba_geo("block", map = TRUE))   # blocks_map layer
      raw <- raw[!raw$water_only, ]
      x <- sf::st_sf(geoid = as.character(raw$GEOID), geometry = sf::st_geometry(raw))
      x$place <- unname(sfba_lookup[substr(x$geoid, 1, 5)])
      return(sf::st_transform(clean(x), 4326))
    }
    disk_cached(sprintf("%s_land_close%dm", level, close_m), function() {
      notify(sprintf("Building %s map shapes (first time only)...", geo_word[[level]]),
                              duration = 6)
      raw <- in_root(root, load_sfba_geo(level, map = FALSE))   # exact, water included
      raw <- raw[!raw$water_only, ]
      x <- sf::st_sf(geoid = as.character(raw$GEOID), geometry = sf::st_geometry(raw)) |>
        sf::st_transform(3310) |>
        sf::st_make_valid()
      x$place <- unname(sfba_lookup[substr(x$geoid, 1, 5)])
      x <- suppressWarnings(sf::st_intersection(x, land_mask()))
      sf::st_transform(clean(x), 4326)
    })
  }

  get_level <- function(level) {
    stopifnot(level %in% c("state", "county", "tract", "block_group", "block"))
    if (is.null(cache[[level]])) {
      if (level == "block")
        notify("Loading census blocks (~100,000 polygons); this takes a while.",
                                duration = 8, type = "warning")
      cache[[level]] <- load_level(level)
    }
    cache[[level]]
  }
  list(get = get_level)
}

# -----------------------------------------------------------------------------
# Baseline outcomes (combine_baseline_outcomes.R output)
# -----------------------------------------------------------------------------
load_baseline <- function(root) {
  f <- file.path(root, baseline_outcomes_file)
  if (!file.exists(f))
    stop("Baseline outcomes not found: ", baseline_outcomes_file,
         "\n  Run scripts/02_baseline_outcomes/combine_baseline_outcomes.R first.")
  d <- readr::read_csv(
    f,
    col_types = readr::cols(geoid = "c", geolevl = "c", year = "c", age_grp = "c",
                            mx = "d", mx_lower = "d", mx_upper = "d", q_flag = "i",
                            .default = "c"),
    show_col_types = FALSE
  )
  d |>
    dplyr::mutate(
      # One map layer per source x geography x year
      dataset = sprintf("%s \u00b7 %s \u00b7 %s", source, geolevl, year),
      unit    = unit_for(mx_name)
    )
}

# -----------------------------------------------------------------------------
# Display helpers
# -----------------------------------------------------------------------------

# Rates are stored per person; show them per 100,000 (or % for prevalence)
unit_for <- function(mx_name) {
  dplyr::case_when(
    mx_name == "prevalence"             ~ "%",
    mx_name == "deaths per person-year" ~ "deaths per 100,000 person-years",
    mx_name == "cases per person-year"  ~ "cases per 100,000 person-years",
    TRUE                                ~ mx_name
  )
}
unit_scale <- function(mx_name) ifelse(mx_name == "prevalence", 100, 1e5)

q_flag_labels <- c(`0` = "Reliable", `1` = "Imputed", `2` = "Unstable", `3` = "No estimate")
q_flag_label  <- function(q) unname(ifelse(is.na(q), "\u2014", q_flag_labels[as.character(q)]))

# Age bands in numeric order ("<1 year", "1 to 4", ..., "85 plus")
sort_ages <- function(x) {
  x <- unique(x)
  lo <- suppressWarnings(as.numeric(sub("^\\D*?(\\d+).*$", "\\1", x)))
  lo[grepl("^<", x)] <- -1
  x[order(lo, x, na.last = TRUE)]
}

# Highest age in an age band: "15 to 24" -> 24, "<1 year" -> 0,
# "85 plus" / "85+" -> Inf, "0 to 17" -> 17. NA if the band has no number.
age_band_hi <- function(x) {
  nums <- regmatches(x, gregexpr("[0-9]+", x))
  hi <- vapply(nums, function(n) if (length(n)) max(as.numeric(n)) else NA_real_, numeric(1))
  hi[grepl("plus|\\+|and over|older", x, ignore.case = TRUE)] <- Inf
  lt <- grepl("^\\s*<", x)
  hi[lt] <- hi[lt] - 1
  hi
}

# Minimum age the HIA uses for an outcome (outcome_min_age in config.R, shared
# with hia_person.R); 0 when the outcome has none or the setting is missing
min_age_for <- function(otcm) {
  m <- if (exists("outcome_min_age", envir = globalenv()))
    get("outcome_min_age", envir = globalenv()) else NULL
  if (is.null(m) || !otcm %in% names(m)) 0 else unname(m[[otcm]])
}

fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), "\u2014", formatC(signif(x, digits), format = "fg", big.mark = ","))
}

# Signed, for changes: "+1.2", "-0.35"
fmt_signed <- function(x, digits = 3) {
  ifelse(is.na(x), "\u2014",
         paste0(ifelse(x > 0, "+", ""), formatC(signif(x, digits), format = "fg", big.mark = ",")))
}

# 99 -> "99th", 99.5 -> "99.5th"
ordinal <- function(p) {
  p <- signif(p, 4)
  if (p != round(p)) return(paste0(p, "th"))
  suf <- if (p %% 100 %in% 11:13) "th" else c("th", "st", "nd", "rd", rep("th", 6))[p %% 10 + 1]
  paste0(p, suf)
}

geo_word <- c(state = "state", county = "county", tract = "census tract",
              block_group = "census block group", block = "census block")
