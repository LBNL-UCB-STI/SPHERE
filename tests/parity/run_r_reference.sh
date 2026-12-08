#!/usr/bin/env bash
# Regenerate tests/parity/reference from Emily Gemmell's R code (SPHERE_R 4739de4).
# Needs Rscript with arrow, dplyr, tidyr, purrr, readr, stringr, tibble, matrixStats,
# and Python with sphere installed. Usage: tests/parity/run_r_reference.sh [Rscript]
set -euo pipefail
rscript=${1:-Rscript}
repo=$(git rev-parse --show-toplevel)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
git -C "$repo" archive 4739de4 | tar -x -C "$work"
python "$repo/tests/parity/make_inputs.py" "$work"
cat > "$work/config/projects/parity.R" <<'R'
list(comparisons = data.frame(reference = c("counterfactual", "counterfactual", "baseline"),
                              test      = c("baseline", "future", "future")))
R
python - "$work" <<'P'
import sys
from pathlib import Path

root = Path(sys.argv[1])
script = root / "scripts/04_hia/hia_person.R"
text = script.read_text()


def replace(old, new):
    global text
    assert text.count(old) == 1, old
    text = text.replace(old, new)


# Fewer simulations, two stratified runs, and a copy of the random draws.
replace("n_sim <- 1000L", "n_sim <- 50L")
replace(
    "  # Other runs with different strata",
    '  ,"strat_county", "Lung cancer mortality", "IHME", "county", "IHME", '
    'list(c("sex_grp", "race_grp")), list(0L), "stratified"\n'
    '  ,"strat_imputed", "Ischemic heart disease mortality", "CDC Wonder", "county", '
    '"CDC Wonder", list(c("race_grp")), list(0:2), "stratified, imputed"\n'
    "  # Other runs with different strata",
)
replace(
    "  rate_draws[rates$mx == 0, ] <- 0\n",
    "  rate_draws[rates$mx == 0, ] <- 0\n"
    "  z_out <- as.data.frame(z_draws[dk_idx, , drop = FALSE])\n"
    "  z_out <- cbind(run_id = run_id, rr_key = rr_row$exposure, rate_key = rates$rate_key, z_out)\n"
    "  b_out <- as.data.frame(t((beta_draws - rr_row$beta_central) / se_beta))\n"
    '  b_out <- cbind(run_id = run_id, rr_key = rr_row$exposure, rate_key = "beta", b_out)\n'
    '  saved_draws[[paste(run_id, rr_row$exposure)]] <<- rbind(b_out, z_out)\n',
)
replace("all_totals <- list()\n", "all_totals <- list()\nsaved_draws <- list()\n")
text += '\narrow::write_parquet(bind_rows(saved_draws), file.path(out_dir, "draws.parquet"))\n'
script.write_text(text)
P
(cd "$work" && "$rscript" scripts/04_hia/hia_person.R parity)
out="$repo/tests/parity/reference"
rm -rf "$out" && mkdir -p "$out"
cp -R "$work"/results/parity/hia_tract_*/. "$out/"
rm -f "$out/hia_config.rds"
cp -R "$work/data/processed/parity/prep_20260101_000000" "$out/prep"
cp "$work/data/processed/all_baseline_outcomes.csv" "$out/"
find "$out" -name totals_wide.csv -delete
find "$out" -name "*.csv" -not -path "*/prep/*" -exec gzip -9n {} +
