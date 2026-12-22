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


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate one CME-surrogate run or rebuild the full run index")
    parser.add_argument("--manifest", required=True, help="Path to experiments/cme_surrogate_v1/manifest.csv")
    parser.add_argument("--experiment", default=str(cme_surrogate.default_experiment_dir()), help="Experiment output directory")
    parser.add_argument("--case-id", help="Validate a single case instead of the whole experiment")
    args = parser.parse_args()

    manifest_df = cme_surrogate.load_manifest(args.manifest)
    experiment_dir = Path(args.experiment)
    stale_after_hours = float(cme_surrogate.DEFAULT_DESIGN_CONFIG["stale_after_hours"])

    if args.case_id:
        matches = manifest_df[manifest_df["case_id"] == args.case_id]
        if matches.empty:
            raise SystemExit(f"Unknown case_id: {args.case_id}")
        record = cme_surrogate.validate_run(matches.iloc[0].to_dict(), experiment_dir, stale_after_hours=stale_after_hours)
        print(json.dumps(record, indent=2, default=cme_surrogate.json_default))
        return

    try:
        cme_surrogate.check_experiment_identity(
            manifest_df, experiment_dir, cme_surrogate.load_run_index(experiment_dir / "run_index.csv")
        )
    except ValueError as exc:
        parser.error(str(exc))
    run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
    cme_surrogate.write_verification_report(experiment_dir, run_index)
    print(json.dumps(cme_surrogate.summarize_status_counts(run_index), indent=2))


if __name__ == "__main__":
    main()
