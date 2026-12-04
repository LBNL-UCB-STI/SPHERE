# =============================================================================
# prepare_sfba_blocks.R — run ONCE to create the SFBA census block and
# BLOCK GROUP file
#
# Blocks: downloads the 2019 TIGER/Line California block file (2010-vintage
# blocks, tabblock10, which nest in the 2019 tracts), keeps the 9 SFBA
# counties, flags water-only blocks and checks that every block nests in a
# tract in sfba_tracts.
#
# Block groups (BGs): 2019 TIGER/Line block groups are the 2010-Census block
# groups (delineated to hold about 600–3,000 people), so they nest in the same
# 2019 tracts and are made of the same 2010 blocks. A block's BG is the first
# digit of its 4-digit block number, so
#
#     bg_geoid = first 12 characters of the 15-character block GEOID
#
# Persons already assigned a block in prepare_exposure_population.R therefore
# get their BG from block_geoid; prep does NOT need to be re-run. The BG
# polygons written here are for checks and maps:
#   - layer "block_groups"    TIGER/Line BGs (full extent, incl. water)
#   - layer "block_groups_cb" cartographic-boundary BGs (clipped to the
#                             shoreline, 1:500,000) — use these for maps, like
#                             the cb tracts in the map scripts
#
# Checks: every land block's 12-character prefix is a BG in the file; each
# land block lies in the BG polygon with that ID (spatial check); every BG
# nests in a tract in sfba_tracts. Optionally (check_population), persons per
# BG from a prep population file, against the 600–3,000 target.
#
# Water: blocks are small enough that nearly every block is either all land
# or all water, so flagging ALAND == 0 handles most of what clipping did for
# tracts. Unclipped polygons are kept for the residence -> block spatial
# join (clipping can push shoreline points out of every block). A
# water-erased copy of the blocks for mapping is optional (erase_water = TRUE;
# slow).
#
# Writes a GeoPackage (sfba_blocks_file in config.R) with layers "blocks",
# "block_groups", "block_groups_cb" [and "blocks_land_clipped"].
# =============================================================================

library(sf)
library(dplyr)
source("config.R")

erase_water <- FALSE    # TRUE adds a "blocks_land_clipped" layer for maps (needs tigris)

# Optional: a prep population file (prepare_exposure_population.R) with
# block_geoid, to report persons per block group; NULL = skip
check_population <- NULL   # e.g. "data/processed/port_elec/prep_20261113_1450_population.parquet"
bg_target        <- c(600, 3000) # just used for population checking - block groups usually have 600-3000 residents

raw_dir <- dirname(sfba_blocks_file)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

if (!grepl("\\.gpkg$", sfba_blocks_file, ignore.case = TRUE))
  stop("sfba_blocks_file in config.R must end in .gpkg (currently: ", sfba_blocks_file, ")")

# Download (once) and unzip a Census zip file; returns the path of its .shp
get_shp <- function(url) {
  zip_file <- file.path(raw_dir, basename(url))
  if (!file.exists(zip_file)) {
    options(timeout = max(1800, getOption("timeout")))   # the CA block file is several hundred MB
    download.file(url, zip_file, mode = "wb")
  }
  unzip(zip_file, exdir = raw_dir)
  file.path(raw_dir, sub("\\.zip$", ".shp", basename(zip_file)))
}

# =============================================================================
# 1. Blocks (unchanged)
# =============================================================================

blk_url <- sprintf("https://www2.census.gov/geo/tiger/TIGER%d/TABBLOCK/tl_%d_%s_tabblock10.zip",
                   tiger_year, tiger_year, ca_fips)

blk <- st_read(get_shp(blk_url), quiet = TRUE) %>%
  filter(COUNTYFP10 %in% sfba_fips_3) %>%
  transmute(
    GEOID       = GEOID10,
    bg_geoid    = substr(GEOID10, 1, 12),
    tract_geoid = substr(GEOID10, 1, 11),
    county_fips = paste0(STATEFP10, COUNTYFP10),
    ALAND       = ALAND10,
    AWATER      = AWATER10,
    water_only  = ALAND10 == 0
  ) %>%
  st_transform(st_crs(sfba_tracts))

stopifnot("Block GEOIDs must have 15 characters" = all(nchar(blk$GEOID) == 15),
          "Duplicated block GEOIDs"               = !anyDuplicated(blk$GEOID))

no_tract <- blk %>% st_drop_geometry() %>% filter(!tract_geoid %in% sfba_geoids)
message(sprintf("%s SFBA blocks; %s water-only.",
                format(nrow(blk), big.mark = ","), format(sum(blk$water_only), big.mark = ",")))
if (nrow(no_tract) > 0) {
  message(sprintf("%s blocks (%s water-only) are in tracts not in sfba_tracts — usually all-water tracts removed during tract cleaning:",
                  nrow(no_tract), sum(no_tract$water_only)))
  print(count(no_tract, tract_geoid, water_only))
}
missing_tracts <- setdiff(sfba_geoids, blk$tract_geoid)
if (length(missing_tracts) > 0)
  warning("Tracts in sfba_tracts with no blocks (vintage mismatch?): ",
          paste(head(missing_tracts, 10), collapse = ", "))

# =============================================================================
# 2. Block groups
# =============================================================================

bg_url <- sprintf("https://www2.census.gov/geo/tiger/TIGER%d/BG/tl_%d_%s_bg.zip",
                  tiger_year, tiger_year, ca_fips)
cb_url <- sprintf("https://www2.census.gov/geo/tiger/GENZ%d/shp/cb_%d_%s_bg_500k.zip",
                  tiger_year, tiger_year, ca_fips)

read_bg <- function(shp) {
  st_read(shp, quiet = TRUE) %>%
    filter(COUNTYFP %in% sfba_fips_3) %>%
    transmute(
      GEOID       = as.character(GEOID),
      tract_geoid = substr(GEOID, 1, 11),
      county_fips = paste0(STATEFP, COUNTYFP),
      ALAND       = as.numeric(ALAND),
      AWATER      = as.numeric(AWATER),
      water_only  = ALAND == 0
    ) %>%
    st_transform(st_crs(sfba_tracts))
}

bg    <- read_bg(get_shp(bg_url))
bg_cb <- read_bg(get_shp(cb_url))

stopifnot("Block group GEOIDs must have 12 characters" = all(nchar(bg$GEOID) == 12),
          "Duplicated block group GEOIDs"              = !anyDuplicated(bg$GEOID))
message(sprintf("%s SFBA block groups (%s water-only); cartographic file: %s.",
                format(nrow(bg), big.mark = ","), format(sum(bg$water_only), big.mark = ","),
                format(nrow(bg_cb), big.mark = ",")))

# --- Checks: blocks <-> block groups --------------------------------------------
land_blk <- blk %>% filter(!water_only)

# a. Every land block's 12-character prefix is a BG in the file
bad_id <- setdiff(unique(land_blk$bg_geoid), bg$GEOID)
if (length(bad_id) > 0)
  stop(length(bad_id), " block-group IDs taken from land blocks are not in the BG file ",
       "(vintage mismatch?), e.g. ", paste(head(bad_id, 5), collapse = ", "))

# b. Each land block lies in the BG polygon with that ID (point inside the block)
pts    <- suppressWarnings(st_point_on_surface(st_geometry(land_blk)))
hit    <- st_intersects(pts, bg)
in_own <- mapply(function(i, b) any(bg$GEOID[i] == b), hit, land_blk$bg_geoid)
if (!all(in_own)) {
  warning(sprintf("%d of %s land blocks are not inside the BG polygon of their ID ",
                  sum(!in_own), format(nrow(land_blk), big.mark = ",")),
          "(boundary updates after 2010). Their persons still go to the BG of their ID: ",
          paste(head(land_blk$GEOID[!in_own], 5), collapse = ", "), call. = FALSE)
} else {
  message("Every land block lies in the block group of its ID.")
}

# c. Block groups nest in sfba_tracts; land BGs have blocks
bg_no_tract <- bg %>% st_drop_geometry() %>% filter(!tract_geoid %in% sfba_geoids)
if (nrow(bg_no_tract) > 0)
  message(sprintf("%d block groups (%d water-only) are in tracts not in sfba_tracts.",
                  nrow(bg_no_tract), sum(bg_no_tract$water_only)))
bg_no_blk <- bg %>% filter(!water_only, !GEOID %in% land_blk$bg_geoid)
if (nrow(bg_no_blk) > 0)
  warning(nrow(bg_no_blk), " land block groups have no land blocks: ",
          paste(head(bg_no_blk$GEOID, 5), collapse = ", "), call. = FALSE)

# d. Cartographic BGs: same IDs (water-only BGs may be missing there)
cb_extra <- setdiff(bg_cb$GEOID, bg$GEOID)
if (length(cb_extra) > 0)
  warning(length(cb_extra), " cartographic BGs are not in the TIGER/Line BG file.", call. = FALSE)
cb_miss <- setdiff(bg$GEOID[!bg$water_only], bg_cb$GEOID)
if (length(cb_miss) > 0)
  warning(length(cb_miss), " land BGs have no cartographic polygon (they will be grey on maps): ",
          paste(head(cb_miss, 5), collapse = ", "), call. = FALSE)

# Blocks per land BG
n_blk <- land_blk %>% st_drop_geometry() %>% count(bg_geoid)
message(sprintf("Land blocks per block group: median %d (range %d–%d).",
                as.integer(median(n_blk$n)), min(n_blk$n), max(n_blk$n)))

# --- Optional: persons per block group from a prep population file -----------
if (!is.null(check_population)) {
  pp <- arrow::read_parquet(check_population, col_select = "block_geoid")
  if (!"block_geoid" %in% names(pp)) stop(check_population, " has no block_geoid.")
  bgp <- count(tibble(bg_geoid = substr(as.character(pp$block_geoid), 1, 12)), bg_geoid)
  q   <- quantile(bgp$n, c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1))
  message(sprintf("Persons per block group (%s BGs with residents): ",
                  format(nrow(bgp), big.mark = ",")),
          paste(sprintf("%s %s", names(q), format(round(q), big.mark = ",")), collapse = " | "))
  message(sprintf("Below %s: %d BGs (%.1f%%); within %s–%s: %.1f%%; above %s: %d BGs.",
                  format(bg_target[1], big.mark = ","), sum(bgp$n < bg_target[1]),
                  100 * mean(bgp$n < bg_target[1]),
                  format(bg_target[1], big.mark = ","), format(bg_target[2], big.mark = ","),
                  100 * mean(bgp$n >= bg_target[1] & bgp$n <= bg_target[2]),
                  format(bg_target[2], big.mark = ","), sum(bgp$n > bg_target[2])))
}

# =============================================================================
# 3. Write
# =============================================================================

# A GeoPackage keeps full field names, large ALAND/AWATER values, a TRUE/FALSE
# water_only column and several layers in one file; a shapefile does none of these.
st_write(blk, sfba_blocks_file, layer = "blocks", delete_layer = TRUE, quiet = TRUE)
st_write(bg,    sfba_blocks_file, layer = "block_groups",    delete_layer = TRUE, quiet = TRUE)
st_write(bg_cb, sfba_blocks_file, layer = "block_groups_cb", delete_layer = TRUE, quiet = TRUE)

if (erase_water) {
  land    <- blk %>% filter(!water_only)
  clipped <- tigris::erase_water(land, year = tiger_year)

  # Erasing water can leave line or point slivers (e.g. a block reduced to its
  # shoreline). Keep only the polygon parts, then rebuild one MULTIPOLYGON per block.
  clipped <- clipped[st_geometry_type(clipped) %in%
                       c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION"), ]
  clipped <- st_collection_extract(clipped, "POLYGON", warn = FALSE)
  clipped <- clipped[!st_is_empty(clipped), ] %>%
    group_by(GEOID, bg_geoid, tract_geoid, county_fips, ALAND, AWATER, water_only) %>%
    summarise(do_union = FALSE, .groups = "drop") %>%
    st_cast("MULTIPOLYGON")

  n_lost <- nrow(land) - nrow(clipped)
  if (n_lost > 0)
    message(sprintf("%s land blocks have no polygon area left after erasing water (dropped from the map layer only).",
                    format(n_lost, big.mark = ",")))

  st_write(clipped, sfba_blocks_file, layer = "blocks_land_clipped", delete_layer = TRUE, quiet = TRUE)
}

message("Written: ", sfba_blocks_file, " (layers: ",
        paste(st_layers(sfba_blocks_file)$name, collapse = ", "), ")")
