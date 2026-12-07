# =============================================================================
# app/R/labels.R — wording for scenarios, sources, pollutants and outcomes
#
# Where the app gets labels, first match wins:
#   scenarios, sources   config/projects/<project>.R: scenario_labels,
#                        source_labels (the project of the selected HIA run)
#   pollutants, outcomes config.R: pollutant_labels, outcome_labels
#   anything else        the fallbacks below; otherwise the name as it is
# Keep project wording in the project file; the fallbacks only cover names no
# config file labels.
# =============================================================================

fallback_labels <- list(
  scenario  = c(counterfactual = "Counterfactual"),
  source    = c(road_total = "All road traffic", Total = "All road traffic"),
  pollutant = c(PM25 = "PM2.5", NO2 = "NO2", BC = "BC"),
  outcome   = character(0)
)

# Named character vector from config.R (global), or empty
config_labels <- function(name) {
  x <- if (exists(name, envir = globalenv())) get(name, envir = globalenv()) else NULL
  if (is.character(x) && !is.null(names(x))) x else character(0)
}

# Labels for one project: project file over config.R over fallbacks. The
# project file is read fresh each time an HIA run is selected, so edits show
# without restarting the app.
project_labels <- function(root, project) {
  cfg <- tryCatch(in_root(root, load_project(project)), error = function(e) {
    message("Labels: couldn't load project '", project, "' (", conditionMessage(e), ")")
    list()
  })
  pick <- function(x) if (is.character(x) && !is.null(names(x))) x else character(0)
  merge <- function(...) {                       # later arguments win
    out <- c(...)
    out[!duplicated(names(out), fromLast = TRUE)]
  }
  list(
    scenario  = merge(fallback_labels$scenario, pick(cfg$scenario_labels)),
    source    = merge(fallback_labels$source,   pick(cfg$source_labels)),
    pollutant = merge(fallback_labels$pollutant, config_labels("pollutant_labels")),
    outcome   = merge(fallback_labels$outcome,   config_labels("outcome_labels"))
  )
}

lbl <- function(x, labels) unname(ifelse(x %in% names(labels), labels[x], x))
