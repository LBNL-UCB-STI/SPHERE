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

  # ---- HIA ---------------------------------------------------------------
  # One row per comparison. reference = "counterfactual" gives a baseline burden
  # analysis of the test scenario; otherwise delta = test - reference.
  comparisons = data.frame(
    reference = c("counterfactual", "baseline"),
    test      = c("baseline",       "BF-06EP")
  ),
  hia_sources = c("PortRelated", "NonPort", "Passenger")   # NULL = every source in the manifest
)
