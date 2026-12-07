# config/projects/port_elec.R
# Project settings for prepare_exposure_population.R and hia_person.R.
# The last expression must be a list. Anything left out uses the defaults in config.R.

list(
  # ---- Prep --------------------------------------------------------------
  scenarios      = NULL,         # NULL = every scenario folder (baseline, BF-06EP, ...)
  grid_scenario  = "baseline",
  pollutant_cols = c(PM25 = "TotalPM25", NO2 = "NO2", BC = "BC"),
  source_labels  = c(PortRelated = "Port", NonPort = "Non-port",
                     Unknown_gateway = "Unknown gateway"),
  scenario_labels = c(baseline  = "2018 baseline",   # used for plots and mapping,
                      "BF-1EP"  = "2050 baseline",   # never in file names
                      "HF-1EP"  = "High fuel price",
                      "BF-06EP" = "Low electricity price"),

  # ---- HIA ---------------------------------------------------------------
  # One row per comparison. reference = "counterfactual" gives a baseline burden
  # analysis of the test scenario; otherwise delta = test - reference.
  comparisons = data.frame(
    reference = c("counterfactual", "baseline", "BF-1EP", "BF-1EP"),
    test      = c("baseline",       "BF-1EP",   "HF-1EP", "BF-06EP")
  ),
  hia_sources = c("PortRelated", "NonPort", "Passenger")   # NULL = every source in the manifest
)

# To check individual project labels and defaults, from the console, source the main config and run:
# source("config.R")
# names(project_defaults)
# load_project("port_elec")$scenario_labels     # replace with project name
