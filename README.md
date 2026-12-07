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

| Part | Language |
| --- | --- |
| Health calculation (`hia_person.R`) | Python, checked against R |
| PILATES entry point and container | Python |
| Baseline rates, exposure preparation, boundaries, tools, Shiny app | R, see [README_R.md](README_R.md) |

Results have not yet been checked on a real project. Don't publish them.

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
    baseline_outcomes: all_baseline_outcomes.csv              # from the R scripts
    reference_concentrations: null                            # another run, for the change
```

`sphere_manifest.yaml` is written last. It records input checksums and how many
people were used, dropped, or had no baseline rate.

- Each simulated person counts as one. Results are not weighted to Census totals.
- Baseline rates are fixed, mostly 2019, for every simulated year.
- Baseline rates include restricted data. Never commit them or add them to an image.

## Run on a SPHERE_R project

Use a prep folder from `prepare_exposure_population.R`:

```sh
sphere hia --prep data/processed/port_elec/prep_<timestamp> \
  --outcomes data/processed/all_baseline_outcomes.csv \
  --comparison counterfactual:baseline --comparison baseline:BF-1EP \
  --output results/port_elec/python
```

## Method settings

Relative risks, outcome runs, age groups and minimum ages are in
[`src/sphere/method.yaml`](src/sphere/method.yaml).

## Comparison with R

`tests/test_r_parity.py` feeds R's random draws to the Python code and requires
every result table to match. Python's own draws differ from R's, so medians and
intervals differ slightly in normal use. `tests/parity/run_r_reference.sh`
regenerates the R results from made-up data.

## Releases

A GitHub release tagged `vMAJOR.MINOR.PATCH` publishes
`ghcr.io/lbnl-ucb-sti/sphere:<tag>` for AMD64 and ARM64. No `latest` tag is
published.
