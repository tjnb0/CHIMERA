#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import cme_surrogate


def compact_dataset_summary(dataset_summary: dict) -> dict:
    dataset = dataset_summary.get("dataset", {})
    excluded_cases = dataset_summary.get("excluded_cases", [])
    return {
        "generated_at": dataset_summary.get("generated_at"),
        "channel_names": dataset_summary.get("channel_names", []),
        "input_parameter_names": dataset_summary.get("input_parameter_names", []),
        "derived_parameter_names": dataset_summary.get("derived_parameter_names", []),
        "time_grid_size": len(dataset_summary.get("time_grid", [])),
        "dataset": {
            "solver_sha256": dataset.get("solver_sha256"),
            "n_cases": dataset.get("n_cases", 0),
            "path": dataset.get("path", ""),
            "quality_filtered": dataset.get("quality_filtered", True),
            "cohort_label": dataset.get("cohort_label", cme_surrogate.COHORT_LABEL),
        },
        "signal_min": dataset_summary.get("signal_min", {}),
        "signal_max": dataset_summary.get("signal_max", {}),
        "excluded_case_count": len(excluded_cases),
        "excluded_case_examples": excluded_cases[:5],
        "full_summary_path": dataset_summary.get("_summary_path", ""),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Summarize CME-surrogate run status and consolidated datasets")
    parser.add_argument("--experiment", default=str(cme_surrogate.default_experiment_dir()), help="Experiment output directory")
    args = parser.parse_args()

    experiment_dir = Path(args.experiment)
    run_index = cme_surrogate.load_run_index(experiment_dir / "run_index.csv")
    summary = cme_surrogate.write_status_summary(experiment_dir, run_index)

    dataset_summary_path = experiment_dir / "dataset" / "dataset_summary.json"
    dataset_summary = {}
    if dataset_summary_path.exists():
        dataset_summary = json.loads(dataset_summary_path.read_text())
        dataset_summary["_summary_path"] = str(dataset_summary_path)

    payload = {
        "status_summary": summary,
        "dataset_summary": compact_dataset_summary(dataset_summary) if dataset_summary else {},
    }
    cme_surrogate.write_json_atomic(experiment_dir / "experiment_summary.json", payload)
    print(json.dumps(payload, indent=2, default=cme_surrogate.json_default))


if __name__ == "__main__":
    main()
