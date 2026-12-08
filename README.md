# SPHERE

Person-level health impact assessment of traffic-related air pollution (PM2.5,
NO2 and black carbon) in the San Francisco Bay Area. SPHERE runs after
[IMPACTS](https://github.com/LBNL-UCB-STI/IMPACTS) in
[PILATES](https://github.com/LBNL-UCB-STI/PILATES).

## Credit

SPHERE is a Python port of **[SPHERE_R](https://github.com/egemmell/SPHERE_R)**
by Emily Gemmell, based on commit `4739de4`. The health method, relative risks
and baseline-rate preparation come from that work. Please credit the original
when using results from this version. The unmodified R code is on the
`upstream-r` branch.

## Status

Everything in SPHERE_R now has a Python version. The R files stay until the
results are checked on a real project (`port_elec`). Until then, don't publish
results.

| Part | Checked against R |
| --- | --- |
| Health calculation | Every table except `totals_wide.csv`, which is not written, with R's random draws and made-up data |
| Baseline health rates | All sources and imputation fallbacks, with made-up raw files |
| Locating people and joining exposure | 20,000 made-up homes on the real census blocks |
| Comparison tool, app | Rewritten, not compared with R. The app uses Streamlit |

## Install

```sh
pip install -e ".[dev]"
pytest
```

## Run after IMPACTS

PILATES writes a bridge file and runs two commands in the container:

```sh
derive_settings_from_pilates --pilates-settings bridge.yaml --output settings.yaml
sphere run --config settings.yaml
```

```yaml
run: {region: sfbay, start_year: 2018, output_run_name: my-run}
sphere:
  output_dir: /app/workspace/sphere/output/2018/my-run
  analysis_geo: tract   # tract, block_group or block
  n_sim: 1000
  seed: 2024
  inputs:
    concentrations: beam_concentration_distribution.parquet   # IMPACTS exposure output
    population: beam_population_distribution.parquet          # IMPACTS exposure output
    urbansim_h5: model_data_2018.h5                           # household census blocks
    baseline_outcomes: all_baseline_outcomes.csv              # from `sphere rates`
    reference_concentrations: null                            # another run, for the change
```

`sphere_manifest.yaml` is written last. It records input checksums and how many
people were used, dropped, or had no baseline rate.

- Each simulated person counts as one. Results are not weighted to Census totals.
- Baseline rates are fixed, mostly 2019, for every simulated year.
- Baseline rates include restricted data. Never commit them or add them to an image.

- Blocks must be 2010 census blocks. Homes outside the nine counties are dropped
  and counted.

## Prepare the health rates

Put the raw files under `data/raw/`, with the names used in
[`src/sphere/rates.py`](src/sphere/rates.py), then run `sphere rates`. Missing CHIS
and CDC PLACES files are downloaded. The other sources need a manual download or a
data request.

## Run a project without PILATES

Needs `pip install -e ".[data]"`. Run from the repository folder, with
concentrations in `data/raw/exposure_data/<project>/<scenario>/` and settings in
[`config/projects/port_elec.yaml`](config/projects/port_elec.yaml).

```sh
sphere boundaries        # once, about 450 MB of public census files
sphere prep port_elec    # people, census blocks and concentrations
sphere hia port_elec     # results/port_elec/hia_<geography>_<time>/
sphere compare RESULTS_A RESULTS_B --output results/comparison
sphere check-chis        # how well neighboring counties predict asthma rates
sphere app               # maps of the rates and results
```

Differences from R: map shapes for blocks use the same filled land outline as the
other levels, and `sphere compare` doesn't read results older than SPHERE_R.

## Method settings

Relative risks, outcome runs, age groups and minimum ages are in
[`src/sphere/method.yaml`](src/sphere/method.yaml).

## Comparison with R

`tests/test_r_parity.py` feeds R's random draws to the Python code and requires
every result table to match. Python's own draws differ from R's, so medians and
intervals differ slightly in normal use. `tests/parity/run_r_reference.sh`
and `tests/parity/run_r_rates.sh` regenerate the R results from made-up data.

## Releases

A GitHub release tagged `vMAJOR.MINOR.PATCH` publishes
`ghcr.io/lbnl-ucb-sti/sphere:<tag>` for AMD64 and ARM64. No `latest` tag is
published.
