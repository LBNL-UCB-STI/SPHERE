"""SPHERE commands. Run the data commands from a folder that holds data/ and config/."""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import yaml

from sphere import hia, pilates, standalone


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="sphere", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    def add(name, text):
        return commands.add_parser(name, help=text, description=text)

    add("run", "analyze one PILATES/IMPACTS run").add_argument(
        "--config", type=Path, required=True
    )
    command = add("boundaries", "download 2010 census boundaries (about 450 MB, once)")
    command.add_argument(
        "--no-maps", action="store_true", help="skip the layers used by the app"
    )
    add("rates", "build all_baseline_outcomes.csv from the raw health files")
    command = add("prep", "locate people and join their concentrations")
    command.add_argument("project", help="name of config/projects/<project>.yaml")
    command.add_argument("--population", type=Path, help="ActivitySim persons CSV")
    command = add("hia", "calculate health impacts for a project")
    command.add_argument("project", help="name of config/projects/<project>.yaml")
    command.add_argument(
        "--prep", type=Path, help="default: the project's newest prep folder"
    )
    command.add_argument("--outcomes", type=Path, default=Path("data/processed/all_baseline_outcomes.csv"))  # fmt: skip
    command.add_argument("--analysis-geo", choices=hia.ANALYSIS_GEOS, default="tract")
    command.add_argument("--n-sim", type=int, default=1000)
    command.add_argument("--seed", type=int, default=2024)
    command = add("compare", "compare two result folders")
    command.add_argument("a", type=Path)
    command.add_argument("b", type=Path)
    command.add_argument("--output", type=Path, required=True)
    command.add_argument(
        "--level", choices=["county", *hia.ANALYSIS_GEOS], default="tract"
    )
    add("check-chis", "test how well neighbors predict county asthma rates")
    add("app", "open the map app")
    return parser


def _project(name: str) -> dict:
    return yaml.safe_load(
        Path(f"config/projects/{name}.yaml").read_text(encoding="utf-8")
    )


def _hia(args: argparse.Namespace, stamp: str) -> None:
    project = _project(args.project)
    preps = sorted(Path(f"data/processed/{args.project}").glob("prep_*"))
    if not (args.prep or preps):
        raise SystemExit(f"No prep folder. Run 'sphere prep {args.project}' first.")
    prep = args.prep or preps[-1]
    people, exposures = standalone.load_prep(prep, project.get("sources"))
    output = Path(f"results/{args.project}/hia_{args.analysis_geo}_{stamp}")
    options = {
        "analysis_geo": args.analysis_geo,
        "n_sim": args.n_sim,
        "seed": args.seed,
    }
    comparisons = [tuple(pair) for pair in project["comparisons"]]
    outcomes = hia.read_outcomes(args.outcomes)
    hia.run_comparisons(people, exposures, comparisons, outcomes, output, **options)
    record = {
        "prep": str(prep),
        "outcomes": str(args.outcomes),
        **options,
        "project": project,
    }
    (output / "hia_config.yaml").write_text(
        yaml.safe_dump(record, sort_keys=False), encoding="utf-8"
    )
    shutil.copy(Path(hia.__file__).with_name("method.yaml"), output)


def main(argv: list[str] | None = None) -> None:
    args = _parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s"
    )
    stamp = f"{datetime.now():%Y%m%d_%H%M%S}"
    if args.command == "run":
        pilates.run(yaml.safe_load(args.config.read_text(encoding="utf-8")))
    elif args.command == "hia":
        _hia(args, stamp)
    elif args.command == "app":
        app = Path(__file__).with_name("app.py")
        raise SystemExit(
            subprocess.call([sys.executable, "-m", "streamlit", "run", str(app)])
        )
    else:  # these need the "data" extra, which the PILATES image leaves out
        from sphere import compare, exposure, geography, rates

        if args.command == "boundaries":
            geography.build_boundaries(map_layers=not args.no_maps)
        elif args.command == "rates":
            rates.build_rates()
        elif args.command == "prep":
            exposure.prepare(
                Path("data/raw/exposure_data") / args.project,
                args.population or exposure.POPULATION,
                Path(f"data/processed/{args.project}/prep_{stamp}"),
                grid_scenario=_project(args.project).get("grid_scenario", "baseline"),
            )
        elif args.command == "compare":
            print(
                compare.compare_runs(args.a, args.b, args.output, args.level).pct_diff
            )
        else:
            print(compare.check_chis_imputation().round(2).T)


def derive_settings_from_pilates_cli(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Write SPHERE settings from a PILATES bridge file"
    )
    parser.add_argument("--pilates-settings", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    settings = pilates.derive_settings(
        yaml.safe_load(args.pilates_settings.read_text(encoding="utf-8"))
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(yaml.safe_dump(settings, sort_keys=False), encoding="utf-8")


if __name__ == "__main__":
    main()
