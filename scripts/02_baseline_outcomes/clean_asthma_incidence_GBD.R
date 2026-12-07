# =============================================================================
# clean_asthma_incidence_GBD.R
# Asthma incidence by age and sex, California, 2019 (IHME GBD 2019)
#
# Geography: California (state). hia_person.R attaches the state rate to every
#   person by GEOID prefix ("06"), whatever the analysis geography.
# Units: GBD rates per 100,000 converted to cases per person per year.
# Race/ethnicity: none (race_grp = race_labels[["Total"]]).
# Outputs two outcomes from one file:
#   "Asthma incidence (children)": GBD bands <1 year to 15 to 19
#   "Asthma incidence (adults)":   15 to 19 and older
#   The 15 to 19 band is in both (ages 15-17 children, 18-19 adults; see the
#   IHMEGBDc / IHMEGBDa age lookups in hia_person.R).
#
# Output: data/processed/asthma_incidence_2019_IHMEGBD.csv
#   Checked with check_outcome() (config.R) before writing.
# =============================================================================

library(tidyverse)

source("config.R")

in_file  <- "data/raw/baseline_health_outcomes/IHME_GBD_2019_asthma.csv"
out_file <- "data/processed/asthma_incidence_2019_IHMEGBD.csv"

gbd_sex_map <- c("Male" = "Male", "Males" = "Male", "Female" = "Female", "Females" = "Female",
                 "Both" = "Both", "Both sexes" = "Both")
gbd_aggregate_ages <- c("All ages", "All Ages", "Age-standardized", "Age-standardised")

child_bands <- c("<1 year", "12 to 23 months", "2 to 4", "5 to 9", "10 to 14", "15 to 19")

# =============================================================================
# A. Read and check
# =============================================================================

raw <- read_csv(in_file, col_types = cols(.default = col_character()), show_col_types = FALSE) |>
  filter(Measure == "Incidence", Metric == "Rate", !age %in% gbd_aggregate_ages)

if (nrow(raw) == 0) stop("No Incidence / Rate rows in ", in_file)
if (n_distinct(raw$year) != 1) stop("Expected one year, found: ", paste(unique(raw$year), collapse = ", "))
bad_sex <- setdiff(unique(raw$sex), names(gbd_sex_map))
if (length(bad_sex) > 0) stop("GBD sex values with no mapping: ", paste(bad_sex, collapse = ", "))

# =============================================================================
# B. Clean
# =============================================================================

gbd <- raw |>
  transmute(
    geoid    = ca_fips,
    geolevl  = "state",
    lctn_nm  = "California",
    age_grp  = case_when(
      age == "<1 year"       ~ "<1 year",
      age == "12-23 months"  ~ "12 to 23 months",
      str_detect(age, "\\+") ~ str_replace(age, "\\+ years$", " plus"),      # "95+ years" -> "95 plus"
      .default = str_replace(str_remove(age, " years$"), "-", " to ")       # "5-9 years" -> "5 to 9"
    ),
    sex_grp  = unname(gbd_sex_map[sex]),
    race_grp = race_labels[["Total"]],
    year     = as.character(year),
    source   = "IHMEGBD",
    mx_name  = "cases per person-year",
    # parse_number(): some GBD values have thousands separators ("6,279.76")
    mx       = parse_number(value) / 1e5,   # per 100,000 -> per person
    mx_lower = parse_number(lower) / 1e5,
    mx_upper = parse_number(upper) / 1e5,
    q_flag   = 0L
  )

unk_age <- setdiff(unique(gbd$age_grp), c(child_bands, paste(seq(20, 90, 5), "to", seq(24, 94, 5)),
                                          "95 plus"))
if (length(unk_age) > 0) warning("Age groups not used by the IHMEGBDc/IHMEGBDa lookups: ",
                                 paste(unk_age, collapse = ", "), call. = FALSE)

asth_inc <- bind_rows(
  gbd |> filter(age_grp %in% child_bands) |>
    mutate(otcm_nm = "Asthma incidence (children)"),
  gbd |> filter(!age_grp %in% child_bands | age_grp == "15 to 19") |>
    mutate(otcm_nm = "Asthma incidence (adults)")
) |>
  relocate(otcm_nm, .after = race_grp)

# =============================================================================
# C. Check and write
# =============================================================================

check_outcome(asth_inc, "GBD asthma incidence, state")

message("Incidence (cases per 1,000 per year), both sexes:")
asth_inc |>
  filter(sex_grp == "Both") |>
  transmute(otcm_nm, age_grp, per_1000 = round(1000 * mx, 2)) |>
  print(n = Inf)

write_csv(asth_inc, out_file)
message("Written: ", out_file)
rm(raw, gbd, asth_inc); gc()
