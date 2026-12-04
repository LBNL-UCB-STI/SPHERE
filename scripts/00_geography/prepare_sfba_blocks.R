# =============================================================================
# prepare_sfba_blocks.R — run ONCE to build the SFBA census boundary file
#
# Downloads TIGER/Line tiger_year (config.R) files from the Census Bureau and
# writes one GeoPackage (sfba_blocks_file in config.R) with the layers that
# R/geo.R reads when geo_source = "local":
#
#   analysis layers (exact, unclipped, water included) — assigning persons
#     blocks, block_groups, tracts, counties
#   map layers (water erased, water-only units dropped) — maps only
#     blocks_map, block_groups_map, tracts_map, counties_map
#
# All are 2010-census geographies: TIGER/Line 2011-2019 use the 2010 tracts and
# block groups, and the 2010 blocks (tabblock10). Blocks nest in block groups,
# tracts and counties, so a block GEOID's first 12 / 11 / 5 characters are its
# block group / tract / county.
#
# Downloads (once, kept next to the GeoPackage; not in git):
#   tl_<yr>_06_tabblock10.zip  California blocks (~410 MB)
#   tl_<yr>_06_bg.zip          California block groups
#   tl_<yr>_06_tract.zip       California tracts (also used by R/geo.R for the
#                              California county centroids)
# Counties are built by dissolving tracts by county (tracts nest exactly in
# counties); TIGER/Line publishes counties only as a national file, which is
# not needed. Map layers also download area-water files through tigris (cached).
#
# Checks: GEOID lengths and uniqueness; every block nests in a block group and
# a tract in the files; each land block lies in the block-group polygon of its
# ID; land block groups / tracts have land blocks. Optional: persons per block
# group from a prep folder (check_population).
#
# Map layers are slow (erasing water from ~100,000 blocks); set
# make_map_layers <- FALSE to write the analysis layers only.
# =============================================================================

library(sf)
library(dplyr)

source("config.R")

# =============================================================================
# 0. Settings
# =============================================================================

make_map_layers  <- TRUE   # water-erased *_map layers for maps (needs tigris; slow for blocks)

# Optional: a prep folder from prepare_exposure_population.R, to report persons
# per block group against the usual 600-3,000; NULL = skip
check_population <- NULL   # e.g. "data/processed/port_elec/prep_20261204_091500"
bg_target        <- c(600, 3000)

geo_crs <- 4269            # NAD83 lon/lat, as TIGER/Line

raw_dir <- dirname(sfba_blocks_file)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

if (!grepl("\\.gpkg$", sfba_blocks_file, ignore.case = TRUE))
  stop("sfba_blocks_file in config.R must end in .gpkg (currently: ", sfba_blocks_file, ")")

tiger <- function(dir, file)
  sprintf("https://www2.census.gov/geo/tiger/TIGER%d/%s/%s", tiger_year, dir, file)

urls <- c(
  blocks       = tiger("TABBLOCK", sprintf("tl_%d_%s_tabblock10.zip", tiger_year, ca_fips)),
  block_groups = tiger("BG",       sprintf("tl_%d_%s_bg.zip",         tiger_year, ca_fips)),
  tracts       = tiger("TRACT",    sprintf("tl_%d_%s_tract.zip",      tiger_year, ca_fips))
)

# Download (once) and unzip a Census zip file; returns the path of its .shp
get_shp <- function(url) {
  zip_file <- file.path(raw_dir, basename(url))
  if (!file.exists(zip_file)) {
    options(timeout = max(1800, getOption("timeout")))   # the CA block file is ~410 MB
    download.file(url, zip_file, mode = "wb")
  }
  unzip(zip_file, exdir = raw_dir)
  file.path(raw_dir, sub("\\.zip$", ".shp", basename(zip_file)))
}

# Read a TIGER/Line layer, keep the SFBA, standard columns.
# 2010 blocks use GEOID10 / ALAND10 / ...; the other files GEOID / ALAND / ...
read_tiger <- function(level) {
  x <- st_read(get_shp(urls[[level]]), quiet = TRUE)
  names(x) <- sub("10$", "", names(x))          # GEOID10 -> GEOID, ALAND10 -> ALAND, ...
  x |>
    mutate(GEOID = as.character(GEOID)) |>
    filter(substr(GEOID, 1, 5) %in% sfba_fips) |>
    transmute(
      GEOID,
      county_fips = substr(GEOID, 1, 5),
      ALAND       = as.numeric(ALAND),
      AWATER      = as.numeric(AWATER),
      water_only  = ALAND == 0
    ) |>
    st_transform(geo_crs)
}

# =============================================================================
# 1. Read
# =============================================================================

geo <- lapply(setNames(names(urls), names(urls)), read_tiger)

# Counties: dissolve the SFBA tracts by county (union in California Albers,
# metres, then back to NAD83)
geo$counties <- geo$tracts |>
  st_transform(3310) |>
  group_by(GEOID = county_fips) |>
  summarise(ALAND = sum(ALAND), AWATER = sum(AWATER), .groups = "drop") |>
  mutate(county_fips = GEOID, water_only = ALAND == 0) |>
  select(GEOID, county_fips, ALAND, AWATER, water_only) |>
  st_cast("MULTIPOLYGON") |>
  st_transform(geo_crs)

level_of <- c(blocks = "block", block_groups = "block_group", tracts = "tract", counties = "county")
for (lv in names(geo)) {
  g <- geo[[lv]]
  n <- geoid_nchar[[level_of[[lv]]]]
  if (any(nchar(g$GEOID) != n)) stop(lv, ": GEOIDs are not ", n, " characters long.")
  if (anyDuplicated(g$GEOID))   stop(lv, ": duplicated GEOIDs.")
  message(sprintf("%-13s %7s SFBA units (%s water-only)", lv,
                  format(nrow(g), big.mark = ","), format(sum(g$water_only), big.mark = ",")))
}
if (nrow(geo$counties) != length(sfba_fips))
  stop("Expected ", length(sfba_fips), " SFBA counties, found ", nrow(geo$counties), ".")

# =============================================================================
# 2. Checks: blocks nest in block groups and tracts
# =============================================================================

blk      <- geo$blocks
land_blk <- filter(blk, !water_only)

# a. Every block's 12- and 11-character prefixes are a block group / tract in the files
for (lv in c("block_groups", "tracts")) {
  n   <- geoid_nchar[[level_of[[lv]]]]
  bad <- setdiff(unique(substr(blk$GEOID, 1, n)), geo[[lv]]$GEOID)
  if (length(bad) > 0)
    stop(length(bad), " ", lv, " IDs taken from block GEOIDs are not in the ", lv,
         " file (vintage mismatch?), e.g. ", paste(head(bad, 5), collapse = ", "))
}
message("Every block nests in a block group and a tract of the same vintage.")

# b. Each land block lies in the block-group polygon of its ID (point inside the block)
pts    <- suppressWarnings(st_point_on_surface(st_geometry(land_blk)))
hit    <- st_intersects(pts, geo$block_groups)
in_own <- mapply(function(i, b) any(geo$block_groups$GEOID[i] == b),
                 hit, substr(land_blk$GEOID, 1, 12))
if (!all(in_own)) {
  warning(sprintf("%d of %s land blocks are not inside the block-group polygon of their ID. ",
                  sum(!in_own), format(nrow(land_blk), big.mark = ",")),
          "Their persons still go to the block group of their ID: ",
          paste(head(land_blk$GEOID[!in_own], 5), collapse = ", "), call. = FALSE)
} else {
  message("Every land block lies in the block group of its ID.")
}

# c. Land block groups and tracts have land blocks
for (lv in c("block_groups", "tracts")) {
  n     <- geoid_nchar[[level_of[[lv]]]]
  empty <- setdiff(geo[[lv]]$GEOID[!geo[[lv]]$water_only], unique(substr(land_blk$GEOID, 1, n)))
  if (length(empty) > 0)
    warning(length(empty), " land ", lv, " have no land blocks: ",
            paste(head(empty, 5), collapse = ", "), call. = FALSE)
}

n_blk <- land_blk |> st_drop_geometry() |> count(bg = substr(GEOID, 1, 12))
message(sprintf("Land blocks per block group: median %d (range %d-%d).",
                as.integer(median(n_blk$n)), min(n_blk$n), max(n_blk$n)))

# d. Optional: persons per block group from a prep folder (population.parquet,
#    geoid at block level)
if (!is.null(check_population)) {
  pp <- arrow::read_parquet(file.path(check_population, "population.parquet"), col_select = "geoid")
  if (any(nchar(pp$geoid) != geoid_nchar[["block"]]))
    stop(check_population, ": population geoids are not block GEOIDs (prep_geo must be \"block\").")
  bgp <- count(tibble(bg = substr(as.character(pp$geoid), 1, 12)), bg)
  q   <- quantile(bgp$n, c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1))
  message(sprintf("Persons per block group (%s with residents): ", format(nrow(bgp), big.mark = ",")),
          paste(sprintf("%s %s", names(q), format(round(q), big.mark = ",")), collapse = " | "))
  message(sprintf("Below %s: %.1f%%; %s-%s: %.1f%%; above %s: %.1f%%.",
                  format(bg_target[1], big.mark = ","), 100 * mean(bgp$n < bg_target[1]),
                  format(bg_target[1], big.mark = ","), format(bg_target[2], big.mark = ","),
                  100 * mean(bgp$n >= bg_target[1] & bgp$n <= bg_target[2]),
                  format(bg_target[2], big.mark = ","), 100 * mean(bgp$n > bg_target[2])))
}

# =============================================================================
# 3. Write analysis layers
# =============================================================================
# A GeoPackage keeps full field names, large ALAND/AWATER values, a TRUE/FALSE
# water_only column and several layers in one file; a shapefile does none of these.

for (lv in names(geo))
  st_write(geo[[lv]], sfba_blocks_file, layer = lv, delete_layer = TRUE, quiet = TRUE)

# =============================================================================
# 4. Map layers: water erased, water-only units dropped (counties kept whole)
# =============================================================================

make_map <- function(x, drop_water_only = TRUE) {
  if (drop_water_only) x <- x[!x$water_only, ]
  # Erase in a projected CRS (UTM 10N, metres), as R/geo.R does, then back to NAD83
  y <- tigris::erase_water(st_transform(x, 26910), year = tiger_year)
  # Erasing water can leave line or point slivers. Keep the polygon parts and
  # rebuild one MULTIPOLYGON per unit.
  y <- y[st_geometry_type(y) %in% c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION"), ]
  y <- st_collection_extract(y, "POLYGON", warn = FALSE)
  y <- y[!st_is_empty(y), ]
  y |>
    group_by(GEOID, county_fips, ALAND, AWATER, water_only) |>
    summarise(do_union = FALSE, .groups = "drop") |>
    st_cast("MULTIPOLYGON") |>
    st_transform(geo_crs)
}

if (make_map_layers) {
  if (!requireNamespace("tigris", quietly = TRUE))
    stop("install.packages('tigris') for the map layers, or set make_map_layers <- FALSE.")
  options(tigris_use_cache = TRUE)
  for (lv in names(geo)) {
    message("Map layer ", lv, "_map (erasing water", if (lv == "blocks") "; slow" else "", ")...")
    m <- make_map(geo[[lv]], drop_water_only = lv != "counties")
    n_lost <- sum(!geo[[lv]]$water_only) - nrow(m)
    if (lv != "counties" && n_lost > 0)
      message(sprintf("  %s land %s have no area left after erasing water (map layer only).",
                      format(n_lost, big.mark = ","), lv))
    st_write(m, sfba_blocks_file, layer = paste0(lv, "_map"), delete_layer = TRUE, quiet = TRUE)
  }
}

message("Written: ", sfba_blocks_file, " (layers: ",
        paste(st_layers(sfba_blocks_file)$name, collapse = ", "), ")")
