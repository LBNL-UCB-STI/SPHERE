"""SPHERE commands."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import yaml

from sphere import hia, pilates, standalone


def _comparison(value: str) -> tuple[str, str]:
    reference, separator, test = value.partition(":")
    if not (reference and separator and test) or reference == test:
        raise argparse.ArgumentTypeError("use REFERENCE:TEST, such as counterfactual:baseline")
    return reference, test


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="sphere", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="analyze one PILATES/IMPACTS run")
    run.add_argument("--config", type=Path, required=True)
    project = commands.add_parser("hia", help="analyze a SPHERE_R prep folder")
    project.add_argument("--prep", type=Path, required=True)
    project.add_argument("--outcomes", type=Path, required=True)
    project.add_argument("--output", type=Path, required=True)
    project.add_argument(
        "--comparison", type=_comparison, action="append", required=True,
        metavar="REFERENCE:TEST", help="repeat for more; reference 'counterfactual' gives a burden",
    )  # fmt: skip
    project.add_argument("--source", action="append", help="default: every source")
    project.add_argument("--analysis-geo", choices=hia.ANALYSIS_GEOS, default="tract")
    project.add_argument("--n-sim", type=int, default=1000)
    project.add_argument("--seed", type=int, default=2024)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s")
    if args.command == "run":
        pilates.run(yaml.safe_load(args.config.read_text(encoding="utf-8")))
        return
    people, exposures = standalone.load_prep(args.prep, args.source)
    hia.run_comparisons(
        people, exposures, args.comparison, hia.read_outcomes(args.outcomes), args.output,
        analysis_geo=args.analysis_geo, n_sim=args.n_sim, seed=args.seed,
    )  # fmt: skip


def derive_settings_from_pilates_cli(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Write SPHERE settings from a PILATES bridge file")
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
