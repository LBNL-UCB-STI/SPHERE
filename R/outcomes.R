# =============================================================================
# R/outcomes.R — checks for cleaned baseline health outcome files
#
# Sourced at the end of config.R (after R/geo.R). Settings (race_labels,
# race_grps, sex_codes, outcome_cols, mx_names, FIPS codes, geoid_nchar) live
# in config.R; this file only defines functions. Base R only, so it works
# whether or not the calling script loads tidyverse.
# =============================================================================

for (.v in c("race_grps", "sex_codes", "outcome_cols", "mx_names",
             "geoid_nchar", "sfba_fips", "ca_fips", "impute_k_neighbours"))
  if (!exists(.v)) stop("R/outcomes.R needs `", .v, "` from config.R. Source config.R instead.")
rm(.v)

# Every cleaned outcome dataset passes this before it is written. Stops on any
# problem; warns if rates look like per 1,000 / per 100,000; returns d invisibly.
check_outcome <- function(d, name = deparse(substitute(d))) {
  miss <- setdiff(outcome_cols, names(d))
  if (length(miss) > 0) stop(name, ": missing column(s) ", paste(miss, collapse = ", "))

  # Codes and labels (config.R)
  bad <- setdiff(unique(d$race_grp), race_grps)
  if (length(bad) > 0) stop(name, ": race_grp not in race_labels: ", paste(bad, collapse = ", "))
  bad <- setdiff(unique(d$sex_grp), sex_codes)
  if (length(bad) > 0) stop(name, ": sex_grp not in sex_codes: ", paste(bad, collapse = ", "))
  bad <- setdiff(unique(d$mx_name), mx_names)
  if (length(bad) > 0) stop(name, ": mx_name not in mx_names: ", paste(bad, collapse = ", "))

  # Ages: every row has a band; aggregate rows removed in the cleaning script
  if (anyNA(d$age_grp)) stop(name, ": ", sum(is.na(d$age_grp)), " rows with no age_grp.")
  agg <- intersect(unique(d$age_grp), c("All ages", "All Ages", "Age-standardized"))
  if (length(agg) > 0)
    stop(name, ": aggregate age rows must be removed in the cleaning script: ",
         paste(agg, collapse = ", "))

  # Geography: 2010-census SFBA tracts, SFBA counties, California
  bad <- setdiff(unique(d$geolevl), c("tract", "county", "state"))
  if (length(bad) > 0) stop(name, ": unknown geolevl: ", paste(bad, collapse = ", "))
  n_len <- sum(nchar(d$geoid) != geoid_nchar[d$geolevl])
  if (n_len > 0) stop(name, ": ", n_len, " geoids have the wrong length for their geolevl.")

  bad <- c(unique(d$geoid[d$geolevl == "county" & !d$geoid %in% sfba_fips]),
           unique(d$geoid[d$geolevl == "state"  &  d$geoid != ca_fips]))
  if ("tract" %in% d$geolevl) {
    # Valid: any 2010 SFBA tract, water-only included (tracts of all blocks).
    # Coverage: land tracts only, since persons are assigned to land blocks.
    all_tracts  <- unique(geo_parent(sfba_block_geoids(land_only = FALSE), "tract"))
    land_tracts <- sfba_tract_geoids()     # R/geo.R: tracts of SFBA land blocks
    tr     <- d$geoid[d$geolevl == "tract"]
    bad    <- c(bad, unique(tr[!tr %in% all_tracts]))
    n_miss <- length(setdiff(land_tracts, tr))
    if (n_miss > 0) message(name, ": ", n_miss, " of ", length(land_tracts),
                            " SFBA land tracts have no rate (persons there are dropped from that run).")
  }
  if (length(bad) > 0)
    stop(name, ": ", length(bad), " geoids are not 2010 SFBA tracts / SFBA counties / CA, e.g. ",
         paste(head(bad, 5), collapse = ", "))

  # One row per geography x age x sex x race for each outcome, source and year
  key   <- c("geoid", "age_grp", "sex_grp", "race_grp", "otcm_nm", "source", "year")
  n_dup <- sum(duplicated(as.data.frame(d)[key]))
  if (n_dup > 0) stop(name, ": ", n_dup, " duplicated geoid x age x sex x race rows.")

  # Every row has a rate unless it is flagged as having no estimate (q_flag 3)
  n_na <- sum(is.na(d$mx) & d$q_flag != 3L)
  if (n_na > 0)
    stop(name, ": ", n_na, " rows have no rate (mx is NA) but q_flag is not 3, e.g. ",
         paste(head(unique(paste(d$geoid, d$age_grp, d$sex_grp, d$race_grp, sep = " / ")[
           is.na(d$mx) & d$q_flag != 3L]), 3), collapse = "; "))

  # Units: per person (or per person-year)
  if (any(d$mx < 0, na.rm = TRUE)) stop(name, ": negative mx values.")
  if (any(d$mx > 1, na.rm = TRUE))
    warning(name, ": max mx = ", signif(max(d$mx, na.rm = TRUE), 3),
            " — rates above 1 suggest per 1,000 or per 100,000 units; convert to per person.",
            call. = FALSE)

  message(name, ": OK — ", format(nrow(d), big.mark = ","), " rows; race_grp: ",
          paste(sort(unique(d$race_grp)), collapse = ", "))
  invisible(d)
}

# -----------------------------------------------------------------------------
# Nearest-neighbour imputation of suppressed county rates
# -----------------------------------------------------------------------------
# For each row of `need` (a suppressed county cell), the k nearest California
# counties by centroid distance (ca_county_neighbours(), R/geo.R) that have a
# usable value in the SAME stratum (the `by` columns, e.g. age, sex, race) are
# combined. Two methods:
#
#   "pooled" (counts available, e.g. CDC WONDER deaths): the neighbours are
#     treated as one combined area,
#       mx_imp = sum(count_i) / sum(pop_i)
#       se_imp = sqrt(sum(count_i)) / sum(pop_i)       (Poisson)
#     donors need columns count and pop.
#
#   "mean" (only published estimates available, e.g. survey prevalences):
#       mx_imp = mean(mx_i)
#       se_imp = NA   (the calling script sets the uncertainty; e.g. CHIS uses
#                      the suppression rule, RSE 0.5)
#     donors need column mx.
#
# Fewer than k neighbours are used only if fewer have a value in that stratum
# (n_nb).
#
#   need:   data frame with row_id, geoid (5-digit county) and the `by` columns
#   donors: data frame with geoid, the `by` columns and the method's columns
# Returns one row per imputed row_id: row_id, mx_imp, se_imp, n_nb,
#   nb_geoids (comma-separated, nearest first), max_dist_km.
impute_nearest <- function(need, donors, by, k = impute_k_neighbours,
                           method = c("pooled", "mean")) {
  method <- match.arg(method)
  vals   <- if (method == "pooled") c("count", "pop") else "mx"
  empty  <- data.frame(row_id = integer(), mx_imp = numeric(), se_imp = numeric(),
                       n_nb = integer(), nb_geoids = character(), max_dist_km = numeric())
  if (nrow(need) == 0) return(empty)

  miss <- setdiff(vals, names(donors))
  if (length(miss) > 0) stop("impute_nearest(method = '", method, "'): donors need column(s) ",
                             paste(miss, collapse = ", "))

  need   <- as.data.frame(need)[, c("row_id", "geoid", by)]
  donors <- as.data.frame(donors)
  ok     <- if (method == "pooled") is.finite(donors$count) & is.finite(donors$pop) & donors$pop > 0
            else                    is.finite(donors$mx)
  donors <- donors[ok, c("geoid", by, vals)]
  names(donors)[names(donors) == "geoid"] <- "nb_geoid"

  cand <- merge(need, ca_county_neighbours()[, c("geoid", "nb_geoid", "dist_km")], by = "geoid")
  cand <- merge(cand, donors, by = c("nb_geoid", by))
  if (nrow(cand) == 0) return(empty)

  cand <- cand[order(cand$row_id, cand$dist_km), ]
  cand <- cand[stats::ave(cand$dist_km, cand$row_id, FUN = seq_along) <= k, ]

  do.call(rbind, lapply(split(cand, cand$row_id), function(g) {
    est <- if (method == "pooled")
      c(sum(g$count) / sum(g$pop), sqrt(sum(g$count)) / sum(g$pop))
    else
      c(mean(g$mx), NA_real_)
    data.frame(row_id      = g$row_id[1],
               mx_imp      = est[1],
               se_imp      = est[2],
               n_nb        = nrow(g),
               nb_geoids   = paste(g$nb_geoid, collapse = ","),
               max_dist_km = max(g$dist_km))
  }))
}

# Log-scale 95% CI around an imputed rate from its SE (delta method:
# se_log = se / mx), matching the lognormal rate draws in hia_person.R.
ci_from_se <- function(mx, se, cap = Inf) {
  se_log <- ifelse(mx > 0, se / mx, NA_real_)
  list(lower = mx * exp(-1.96 * se_log),
       upper = pmin(cap, mx * exp(1.96 * se_log)))
}

# County names for impute_src labels: "06041,06097" -> "Marin, Sonoma"
county_names <- function(geoid_list) {
  cty <- load_ca_county_centroids()
  vapply(strsplit(geoid_list, ",", fixed = TRUE),
         function(g) paste(cty$name[match(g, cty$geoid)], collapse = ", "), "")
}
