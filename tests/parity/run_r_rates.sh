#!/usr/bin/env bash
# Regenerate tests/parity/rates.csv.gz from Emily Gemmell's R scripts (SPHERE_R 4739de4)
# and made-up raw files. Downloads about 450 MB of census boundaries.
# Needs Rscript with tidyverse, sf, httr and jsonlite, and Python with sphere installed.
# Usage: tests/parity/run_r_rates.sh WORK_FOLDER [Rscript]
set -euo pipefail
work=$1
rscript=${2:-Rscript}
repo=$(git rev-parse --show-toplevel)
mkdir -p "$work"
git -C "$repo" archive 4739de4 | tar -x -C "$work"
python "$repo/tests/parity/make_raw_rates.py" "$work"
cd "$work"
sed -i.bak 's/^make_map_layers  <- TRUE/make_map_layers  <- FALSE/' scripts/00_geography/prepare_sfba_blocks.R
boundaries=data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_06_sfbablock10.gpkg
[ -f "$boundaries" ] || "$rscript" scripts/00_geography/prepare_sfba_blocks.R
"$rscript" scripts/01_population/prepare_pop_0_17_SEER.R
# The copy with spaces in its name writes the files that the combine script reads.
for script in clean_ac_mortality_tract_USALEEP clean_ac_mortality_county_IHME \
  clean_lcan_mortality_county_IHME clean_ihd_mortality_CDC "clean asthma prevalence CHIS" \
  clean_alri_county_HCAI clean_asthma_incidence_GBD clean_adult_asthma_prevalence_CDCPlaces \
  combine_baseline_outcomes; do
  "$rscript" "scripts/02_baseline_outcomes/$script.R"
done
gzip -9nc data/processed/all_baseline_outcomes.csv > "$repo/tests/parity/rates.csv.gz"
