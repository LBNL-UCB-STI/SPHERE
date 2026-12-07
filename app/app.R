# =============================================================================
# BREATHE HIA explorer (Shiny)
#
# Run from the repo root:   shiny::runApp("app")
#
# Tabs are modules in app/R/ (Shiny sources that folder automatically):
#   mod_baseline.R   Health outcomes at baseline — map of the combined baseline outcomes
#   mod_results.R    Results map    — attributable burden, or the change
#                                     between two scenarios, from hia_person.R
# Planned:
#   mod_burden.R     Burden charts  — bar charts by outcome and scenario
#
# Shared code: setup.R (config.R, data, map layers), results_data.R (reading
# hia_person.R outputs), map_helpers.R (colour scales, drawing), labels.R
# (wording for scenarios, sources, pollutants, outcomes).
# =============================================================================

library(shiny)

root <- find_repo_root()
load_config(root)

baseline <- load_baseline(root)
geo      <- make_geo_store(root)   # map layers, loaded on first use

outcome_choices <- sort(unique(baseline$otcm_nm))

# Keep the tabs in the top bar at any window width (by default they collapse
# into a menu button on narrow windows). bslib 0.9 moved this setting.
navbar_args <- if (utils::packageVersion("bslib") >= "0.9.0") {
  list(navbar_options = bslib::navbar_options(collapsible = FALSE))
} else {
  list(collapsible = FALSE)
}

ui <- do.call(bslib::page_navbar, c(navbar_args, list(
  title = "BREATHE HIA",
  theme = bslib::bs_theme(version = 5, bootswatch = "flatly"),
  bslib::nav_panel("Health outcomes at baseline", baseline_ui("baseline", outcome_choices)),
  bslib::nav_panel("Results map",    results_ui("results")),
  # bslib::nav_panel("Burden charts", burden_ui("burden")),
  # Tabs in one row beside the title at any window width
  header = shiny::tags$style(shiny::HTML("
    .navbar > .container-fluid { flex-wrap: nowrap; }
    .navbar .navbar-nav { flex-direction: row; gap: 1.25rem; }
    .navbar .navbar-collapse { display: flex !important; flex-basis: auto; }
  "))
)))

server <- function(input, output, session) {
  baseline_server("baseline", baseline, geo)
  results_server("results", root, geo)
}

shinyApp(ui, server)
