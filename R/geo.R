# =============================================================================
# R/geo.R — census geography helpers for the BREATHE HIA pipeline
#
# Sourced at the end of config.R, so every script that sources config.R has
# these functions. Settings (tiger_year, geo_source, sfba_blocks_file,
# geoid_nchar, analysis_geo, FIPS codes) live in config.R; this file only
# reads boundaries and works with GEOIDs. Change settings in config.R, not here.
#
# Boundary files are written once by prepare_sfba_blocks.R (one GeoPackage,
# TIGER/Line tiger_year):
#   analysis layers  blocks, block_groups, tracts, counties   (exact, unclipped)
#   map layers       *_map                                    (water erased)
#
# Nothing is read when this file is sourced; each layer is loaded on first use
# and cached for the session.
# =============================================================================

for (.v in c("tiger_year", "geo_source", "sfba_blocks_file", "geoid_nchar",
             "analysis_geo", "sfba_fips", "sfba_fips_3"))
  if (!exists(.v)) stop("R/geo.R needs `", .v, "` from config.R. Source config.R instead.")
rm(.v)

# -----------------------------------------------------------------------------
# GEOIDs
# -----------------------------------------------------------------------------

# Parent GEOID of any GEOID, e.g. geo_parent(block_ids, "tract"). Every
# geography nests in the ones above it, so a parent GEOID is the leading
# characters of a child GEOID:
#   state 06 | county 06001 | tract 06001400100 | block group 060014001001 | block 060014001001000
geo_parent <- function(geoid, level) {
  n <- geoid_nchar[[level]]
  if (any(nchar(geoid) < n, na.rm = TRUE))
    stop("Some GEOIDs are shorter than a ", level, " GEOID (", n, " characters).")
  substr(geoid, 1, n)
}

# -----------------------------------------------------------------------------
# Loading boundaries
# -----------------------------------------------------------------------------

.geo_cache <- new.env()

# Standardise column names across vintages and sources:
# GEOID10 / ALAND10 (2010 blocks in 2011-2019 TIGER) -> GEOID / ALAND
.std_geo <- function(x) {
  for (v in c("GEOID", "ALAND", "AWATER")) {
    if (!v %in% names(x)) {
      alt <- intersect(paste0(v, c("10", "20")), names(x))
      if (length(alt)) names(x)[names(x) == alt[1]] <- v
    }
  }
  if (!"GEOID" %in% names(x)) stop("Boundary layer has no GEOID column.")
  x$GEOID <- as.character(x$GEOID)
  x[substr(x$GEOID, 1, 5) %in% sfba_fips, ]
}

# Counties from tracts: tracts nest exactly in counties, so dissolving them by
# county gives the county polygons without TIGER/Line's national county file.
.dissolve_counties <- function(tr) {
  tr   <- .std_geo(tr)
  fips <- substr(tr$GEOID, 1, 5)
  geom <- sf::st_geometry(sf::st_transform(tr, 3310))
  ids  <- sort(unique(fips))
  out  <- sf::st_sf(
    GEOID  = ids,
    ALAND  = as.numeric(tapply(as.numeric(tr$ALAND),  fips, sum)[ids]),
    AWATER = as.numeric(tapply(as.numeric(tr$AWATER), fips, sum)[ids]),
    geometry = do.call(c, lapply(split(geom, fips)[ids], sf::st_union))
  )
  sf::st_transform(out, sf::st_crs(tr))
}

# Boundaries for one level, cached for the session. All TIGER/Line, tiger_year.
#   level: "county", "tract", "block_group" or "block"
#   map:   FALSE = exact, unclipped polygons (water included) — for assigning
#                  persons and any spatial analysis;
#          TRUE  = water erased, water-only units dropped — for MAPS.
load_sfba_geo <- function(level, map = FALSE) {
  stopifnot(level %in% c("county", "tract", "block_group", "block"))
  key <- paste(level, map, geo_source)
  if (is.null(.geo_cache[[key]])) {
    x <- if (geo_source == "tigris") {
      if (!requireNamespace("tigris", quietly = TRUE))
        stop("install.packages('tigris'), or set geo_source <- \"local\" in config.R.")
      options(tigris_use_cache = TRUE)
      raw <- switch(level,
                    county      = .dissolve_counties(tigris::tracts("CA", sfba_fips_3, year = tiger_year)),
                    tract       = tigris::tracts("CA", sfba_fips_3, year = tiger_year),
                    block_group = tigris::block_groups("CA", sfba_fips_3, year = tiger_year),
                    block       = do.call(rbind, lapply(sfba_fips_3, function(cty)
                      tigris::blocks("CA", cty, year = tiger_year))))
      raw <- .std_geo(raw)
      if (map) {
        raw <- raw[raw$ALAND > 0 | level == "county", ]
        raw <- tigris::erase_water(sf::st_transform(raw, 26910), year = tiger_year)
        raw <- sf::st_collection_extract(raw, "POLYGON", warn = FALSE)
        raw <- raw[!sf::st_is_empty(raw), ]
      }
      raw
    } else {
      if (!file.exists(sfba_blocks_file))
        stop("Boundary file not found: ", sfba_blocks_file, "\n  Run prepare_sfba_blocks.R once.")
      layer <- paste0(c(county = "counties", tract = "tracts", block_group = "block_groups",
                        block = "blocks")[[level]], if (map) "_map" else "")
      lyrs <- sf::st_layers(sfba_blocks_file)$name
      if (!layer %in% lyrs)
        stop("Layer '", layer, "' not in ", sfba_blocks_file, " (layers: ", paste(lyrs, collapse = ", "),
             ").\n  Re-run prepare_sfba_blocks.R", if (map) " with make_map_layers = TRUE" else "", ".")
      sf::st_read(sfba_blocks_file, layer = layer, quiet = TRUE)
    }
    x <- .std_geo(x)
    if (any(nchar(x$GEOID) != geoid_nchar[[level]]))
      stop("Some ", level, " GEOIDs are not ", geoid_nchar[[level]], " characters long.")
    x$water_only <- if ("water_only" %in% names(x)) as.logical(x$water_only) else x$ALAND == 0
    .geo_cache[[key]] <- x
  }
  .geo_cache[[key]]
}

# -----------------------------------------------------------------------------
# Census blocks (~100k polygons)
# -----------------------------------------------------------------------------
# water_only = ALAND == 0. Water-only blocks have no residents by definition.
#   - assigning persons: land_only = TRUE; homes outside a land block are
#     snapped to the nearest land block (prepare_exposure_population.R);
#   - maps: load_sfba_blocks(map = TRUE) (water erased).
load_sfba_blocks <- function(land_only = FALSE, map = FALSE) {
  b <- load_sfba_geo("block", map = map)
  if (land_only) b[!b$water_only, ] else b
}

sfba_block_geoids <- function(land_only = FALSE) load_sfba_blocks(land_only)$GEOID

# -----------------------------------------------------------------------------
# Census block groups, tracts and counties
# -----------------------------------------------------------------------------
# Persons are assigned to BLOCKS only. Their block group / tract / county is
# the leading characters of the block GEOID, so results can be summed to any
# of these levels (analysis_geo, or the by_bg / by_tract / by_county outputs
# of a block-level run) without these polygons. Monte Carlo medians and
# intervals are exact at every level because they are summed within each draw
# in hia_person.R; they cannot be rebuilt afterwards from block results.
# These polygons are for maps (map = TRUE, the default here) and checks. The
# block-derived lists below are the reference set of GEOIDs.
load_sfba_block_groups <- function(map = TRUE) load_sfba_geo("block_group", map = map)
load_sfba_tracts       <- function(map = TRUE) load_sfba_geo("tract",       map = map)
load_sfba_counties     <- function(map = TRUE) load_sfba_geo("county",      map = map)

sfba_tract_geoids <- function() sort(unique(geo_parent(sfba_block_geoids(land_only = TRUE), "tract")))
sfba_bg_geoids    <- function() sort(unique(geo_parent(sfba_block_geoids(land_only = TRUE), "block_group")))

# Polygons and IDs for the active analysis geography (exact TIGER/Line)
analysis_geo_sf <- function(...) switch(analysis_geo,
                                        tract       = load_sfba_geo("tract"),
                                        block_group = load_sfba_geo("block_group"),
                                        block       = load_sfba_blocks(...))
analysis_geoids <- function() switch(analysis_geo,
                                     tract       = sfba_tract_geoids(),
                                     block_group = sfba_bg_geoids(),
                                     block       = sfba_block_geoids(land_only = TRUE))

# -----------------------------------------------------------------------------
# Legacy (old scripts only: baseline_burden_person.R, impact_person.R, old
# prepare_exposure_population.R). The 2019 tract file used there does not line
# up exactly with the 2010 blocks in places; do not use it for new work.
# -----------------------------------------------------------------------------
load_legacy_tracts <- function() sf::st_read(legacy_tract_file, quiet = TRUE)

# -----------------------------------------------------------------------------
# California counties: centroids and nearest neighbours
# -----------------------------------------------------------------------------
# Used to impute suppressed county rates from the nearest counties (see
# impute_nearest() in R/outcomes.R). All 58 California counties, not just the
# SFBA, so SFBA counties on the edge of the region get their true neighbours.
# County polygons are built by dissolving the TIGER/Line tiger_year California
# tract file by county (tracts nest exactly in counties), so no national county
# file is needed; centroids are in California Albers (EPSG 3310, metres). The
# tract file is the one prepare_sfba_blocks.R downloads; if it is not there,
# tigris downloads it. Built once and saved to ca_county_centroid_file
# (config.R); read from that file afterwards. Names from ca_county_names.
load_ca_county_centroids <- function() {
  if (!is.null(.geo_cache[["ca_county_centroids"]])) return(.geo_cache[["ca_county_centroids"]])
  if (file.exists(ca_county_centroid_file)) {
    x <- utils::read.csv(ca_county_centroid_file, colClasses = c(geoid = "character"))
  } else {
    zip_file <- file.path(dirname(sfba_blocks_file),
                          sprintf("tl_%d_%s_tract.zip", tiger_year, ca_fips))
    tr <- if (file.exists(zip_file)) {
      utils::unzip(zip_file, exdir = dirname(zip_file))
      sf::st_read(sub("\\.zip$", ".shp", zip_file), quiet = TRUE)
    } else {
      if (!requireNamespace("tigris", quietly = TRUE))
        stop("Run prepare_sfba_blocks.R (downloads the California tract file), ",
             "or install.packages('tigris').")
      options(tigris_use_cache = TRUE)
      tigris::tracts(ca_fips, year = tiger_year)
    }
    names(tr)[names(tr) %in% c("GEOID10", "GEOID20")] <- "GEOID"
    cty_fips <- substr(as.character(tr$GEOID), 1, 5)
    geom     <- sf::st_geometry(sf::st_transform(tr, 3310))
    cty      <- do.call(c, lapply(split(geom, cty_fips), sf::st_union))
    xy       <- sf::st_coordinates(sf::st_centroid(cty))
    ids      <- sort(unique(cty_fips))
    x <- data.frame(geoid = ids, name = unname(ca_county_names[ids]),
                    x_m = xy[, 1], y_m = xy[, 2])
    if (anyNA(x$name)) stop("County FIPS codes not in ca_county_names (config.R): ",
                            paste(x$geoid[is.na(x$name)], collapse = ", "))
    dir.create(dirname(ca_county_centroid_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(x, ca_county_centroid_file, row.names = FALSE)
    message("Saved California county centroids: ", ca_county_centroid_file)
  }
  if (nrow(x) != 58) warning("Expected 58 California counties, found ", nrow(x), ".")
  .geo_cache[["ca_county_centroids"]] <- x
  x
}

# Every ordered pair of different California counties, with centroid distance
# (km) and rank (1 = nearest). Columns: geoid, nb_geoid, dist_km, rank.
ca_county_neighbours <- function() {
  if (!is.null(.geo_cache[["ca_county_neighbours"]])) return(.geo_cache[["ca_county_neighbours"]])
  x   <- load_ca_county_centroids()
  n   <- nrow(x)
  d   <- as.matrix(stats::dist(x[, c("x_m", "y_m")])) / 1000
  out <- data.frame(geoid    = rep(x$geoid, times = n),    # row of d
                    nb_geoid = rep(x$geoid, each  = n),    # column of d
                    dist_km  = as.vector(d))
  out <- out[out$geoid != out$nb_geoid, ]
  out <- out[order(out$geoid, out$dist_km), ]
  out$rank <- stats::ave(out$dist_km, out$geoid, FUN = seq_along)
  rownames(out) <- NULL
  .geo_cache[["ca_county_neighbours"]] <- out
  out
}
