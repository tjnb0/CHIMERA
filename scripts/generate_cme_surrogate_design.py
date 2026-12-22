#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import cme_surrogate


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate the CME-surrogate experiment design and pilot artifacts")
    parser.add_argument(
        "--config",
        default=str(cme_surrogate.default_experiment_definition_dir() / "design.yaml"),
        help="Path to the experiment design YAML file",
    )
    parser.add_argument(
        "--output-dir",
        default=str(cme_surrogate.default_experiment_dir()),
        help="Directory where pilot outputs are written",
    )
    parser.add_argument(
        "--skip-pilot",
        action="store_true",
        help="Skip the resolution pilot and require production_resolution to already be present in design.yaml",
    )
    parser.add_argument(
        "--force-pilot",
        action="store_true",
        help="Rerun the resolution pilot even if production_resolution is already set",
    )
    args = parser.parse_args()

    config_path = Path(args.config)
    output_dir = Path(args.output_dir)
    repo_path = cme_surrogate.repo_root()
    chimera_path = repo_path / "chimera"
    if not chimera_path.exists():
        raise SystemExit(f"Missing executable: {chimera_path}. Build it first with `make all`.")

    config = cme_surrogate.load_design_config(config_path)
    experiment_dir = config_path.parent
    experiment_dir.mkdir(parents=True, exist_ok=True)

    pilot_cases = cme_surrogate.build_pilot_cases_table(config)

    production_resolution = config.get("production_resolution")
    if args.force_pilot or production_resolution is None:
        if args.skip_pilot:
            raise SystemExit("--skip-pilot requires production_resolution to already be set in design.yaml")
        try:
            pilot_results = cme_surrogate.run_resolution_pilot(config, output_dir, repo_path)
        except ValueError as exc:
            parser.error(str(exc))
        cme_surrogate.write_dataframe_atomic(pilot_results, experiment_dir / "pilot_results.csv")
        config["production_resolution"] = cme_surrogate.choose_production_resolution(pilot_results)
        cme_surrogate.save_design_config(config, config_path)
    elif not (experiment_dir / "pilot_results.csv").exists():
        cme_surrogate.write_dataframe_atomic(pilot_cases.iloc[0:0].copy(), experiment_dir / "pilot_results.csv")

    manifest, derived = cme_surrogate.build_manifest_tables(config)
    cme_surrogate.write_dataframe_atomic(pilot_cases, experiment_dir / "pilot_cases.csv")
    cme_surrogate.write_dataframe_atomic(manifest, experiment_dir / "manifest.csv")
    cme_surrogate.write_dataframe_atomic(derived, experiment_dir / "derived_parameters.csv")
    cme_surrogate.save_design_config(config, config_path)

    print(f"production_resolution={config['production_resolution']}")
    print(f"manifest_cases={len(manifest)}")
    print(f"manifest_path={experiment_dir / 'manifest.csv'}")


if __name__ == "__main__":
    main()
