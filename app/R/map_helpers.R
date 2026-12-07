# =============================================================================
# app/R/map_helpers.R — map drawing shared by every map tab
#
# A tab builds an sf with these columns and calls draw_choropleth():
#   geoid  unit ID (layerId)
#   value  numeric, the mapped value (NA = grey, labelled with na_label)
#   label  HTML shown on hover
#   popup  HTML shown on click
# The colour scale is either a leaflet palette function (colorBin(), ...) or a
# list from result_scale() (custom colours and legend).
# =============================================================================

base_map <- function() {
  leaflet::leaflet(options = leaflet::leafletOptions(preferCanvas = TRUE)) |>
    leaflet::addProviderTiles(leaflet::providers$Esri.WorldGrayCanvas, group = "Grey canvas") |>
    leaflet::addProviderTiles(leaflet::providers$CartoDB.Positron,     group = "Light") |>
    leaflet::addProviderTiles(leaflet::providers$OpenStreetMap,        group = "Streets") |>
    leaflet::addLayersControl(baseGroups = c("Grey canvas", "Light", "Streets"),
                              options = leaflet::layersControlOptions(collapsed = TRUE)) |>
    leaflet::setView(lng = -122.2, lat = 37.75, zoom = 9)
}

na_colour <- "#b3b3b3"   # grey70, as in the map scripts

# Unit outlines. Small units are outlined in their own fill colour
# (color = NA): the browser draws polygon edges soft and semi-transparent, so
# without an outline a hairline of basemap shows between neighbours. The
# slightly stronger edge also reads as a faint boundary. Counties and the
# state outline get a grey line.
fill_opacity <- 0.9
unit_line <- function(level) {
  switch(level,
         state       = list(color = "#4d4d4d", weight = 1.0, opacity = 0.8),
         county      = list(color = "#4d4d4d", weight = 0.8, opacity = 0.7),
         tract       = list(color = NA, weight = 0.6, opacity = fill_opacity),
         block_group = list(color = NA, weight = 0.5, opacity = fill_opacity),
         block       = list(color = NA, weight = 0.4, opacity = fill_opacity))
}

# -----------------------------------------------------------------------------
# Health outcomes at baseline: leaflet palette (viridis). "quantile": up to n classes with
# equal numbers of areas (continuous when there are too few distinct values).
# -----------------------------------------------------------------------------
make_palette <- function(values, scale = c("quantile", "continuous"), n = 5,
                         palette = "viridis", reverse = FALSE) {
  scale <- match.arg(scale)
  v <- values[is.finite(values)]
  # One value (e.g. a state rate) or none: leaflet can't build a legend from a
  # zero-width range, so return a one-entry scale in result_scale()'s format
  if (length(unique(v)) <= 1) {
    col <- leaflet::colorNumeric(palette, domain = c(0, 1))(0.5)
    return(list(fn = function(x) ifelse(is.finite(x), col, na_colour),
                colors = if (length(v)) col else character(0),
                labels = if (length(v)) fmt_num(v[1]) else character(0),
                n_capped = 0))
  }
  if (scale == "quantile") {
    brks <- unique(stats::quantile(v, probs = seq(0, 1, length.out = n + 1), names = FALSE))
    if (length(brks) >= 3)
      return(leaflet::colorBin(palette, bins = brks, na.color = na_colour,
                               reverse = reverse, pretty = FALSE))
  }
  leaflet::colorNumeric(palette, domain = range(v), na.color = na_colour, reverse = reverse)
}

# -----------------------------------------------------------------------------
# Results: colour scales as in map_burden_person.R / map_impact_person.R
#   type "sequential": white -> dark red (#67000d), from 0; for burden
#   type "diverging":  blue (#08306b) - white - red (#67000d), centred on 0 and
#                      symmetric; for change between scenarios (blue = fewer)
#   type "probability": white -> dark blue, 0 to 1
# trans "sqrt" is the signed square root (as signed_sqrt_trans in the map
# scripts). cap_q: the scale ends at this quantile of |value| over units with
# a non-zero value; values beyond it are drawn at the end of the scale.
# Returns list(fn = value -> colour, colors, labels, cap, n_capped).
# -----------------------------------------------------------------------------
col_low  <- "#08306b"
col_mid  <- "#ffffff"
col_high <- "#67000d"

ssqrt     <- function(x) sign(x) * sqrt(abs(x))
ssqrt_inv <- function(x) sign(x) * x^2

result_scale <- function(values, type = c("sequential", "diverging", "probability"),
                         trans = c("sqrt", "linear"), cap_q = 0.99, n_lab = 6,
                         label_fn = fmt_num) {
  type  <- match.arg(type)
  trans <- match.arg(trans)
  v <- values[is.finite(values)]

  if (type == "probability") {
    lims <- c(0, 1); trans <- "linear"
    ramp <- grDevices::colorRamp(c(col_mid, col_low), space = "Lab")
  } else if (type == "diverging") {
    nz <- abs(v[v != 0])
    hi <- if (length(nz)) stats::quantile(nz, cap_q, names = FALSE) else 1
    lims <- c(-hi, hi)
    ramp <- grDevices::colorRamp(c(col_low, col_mid, col_high), space = "Lab")
  } else {
    pos <- v[v > 0]
    hi <- if (length(pos)) stats::quantile(pos, cap_q, names = FALSE) else 1
    lims <- c(0, hi)
    ramp <- grDevices::colorRamp(c(col_mid, col_high), space = "Lab")
  }
  if (!is.finite(lims[2]) || lims[2] <= lims[1]) lims <- c(lims[1], lims[1] + 1)

  tf  <- if (trans == "sqrt") ssqrt     else identity
  inv <- if (trans == "sqrt") ssqrt_inv else identity
  tl  <- tf(lims)
  to_col <- function(x) {
    out <- rep(na_colour, length(x))
    ok  <- is.finite(x)
    if (any(ok)) {
      s <- (tf(pmin(pmax(x[ok], lims[1]), lims[2])) - tl[1]) / (tl[2] - tl[1])
      out[ok] <- grDevices::rgb(ramp(s), maxColorValue = 255)
    }
    out
  }

  # Legend: evenly spaced on the (transformed) colour scale, highest first;
  # the end labels say when values beyond them are drawn at the scale end
  if (type == "diverging" && n_lab %% 2 == 0) n_lab <- n_lab + 1   # odd: 0 in the middle
  brk <- inv(seq(tl[2], tl[1], length.out = n_lab))
  if (type == "diverging") brk[(n_lab + 1) / 2] <- 0
  labs <- label_fn(brk)
  n_hi <- sum(v > lims[2]); n_lo <- sum(v < lims[1])
  if (n_hi > 0) labs[1]      <- paste0("\u2265 ", labs[1])
  if (n_lo > 0) labs[n_lab]  <- paste0("\u2264 ", labs[n_lab])

  list(fn = to_col, colors = to_col(brk), labels = labs, cap = lims,
       n_capped = n_hi + n_lo, cap_q = cap_q)
}

# -----------------------------------------------------------------------------
# Draw (or redraw) the polygons and legend. Legend bottom left, over the
# ocean. fit = TRUE zooms to the data.
# -----------------------------------------------------------------------------
draw_choropleth <- function(proxy, d, scale, legend_title, level, fit = FALSE,
                            na_label = "No estimate") {
  is_pal  <- is.function(scale)
  d$fill  <- if (is_pal) scale(d$value) else scale$fn(d$value)
  line    <- unit_line(level)

  proxy <- proxy |>
    leaflet::clearShapes() |>
    leaflet::clearControls() |>
    leaflet::addPolygons(
      data        = d,
      layerId     = ~geoid,
      fillColor   = ~fill,
      fillOpacity = fill_opacity,
      stroke      = line$weight > 0,
      color       = if (is.na(line$color)) d$fill else line$color,
      weight      = line$weight,
      opacity     = line$opacity,
      label       = ~lapply(label, htmltools::HTML),
      popup       = ~popup,
      highlightOptions = leaflet::highlightOptions(weight = 2, color = "#222222", opacity = 1,
                                                   bringToFront = TRUE)
    )

  any_na <- any(is.na(d$value))
  proxy <- if (is_pal) {
    leaflet::addLegend(proxy, position = "bottomleft", pal = scale, values = d$value,
                       title = legend_title, opacity = 0.9, na.label = na_label,
                       labFormat = leaflet::labelFormat(big.mark = ","))
  } else {
    leaflet::addLegend(proxy, position = "bottomleft",
                       colors = c(scale$colors, if (any_na) na_colour),
                       labels = c(scale$labels, if (any_na) na_label),
                       title = legend_title, opacity = 0.9)
  }

  if (fit && nrow(d) > 0) {
    bb <- unname(sf::st_bbox(d))
    proxy <- leaflet::fitBounds(proxy, bb[1], bb[2], bb[3], bb[4])
  }
  invisible(proxy)
}
