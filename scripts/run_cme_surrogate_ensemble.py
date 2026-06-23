#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
import shlex
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pandas as pd

from scripts import cme_surrogate


def load_pilot_results(manifest_path: Path) -> pd.DataFrame:
    pilot_path = manifest_path.parent / "pilot_results.csv"
    if not pilot_path.exists():
        return pd.DataFrame()
    return pd.read_csv(pilot_path)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run, verify, and summarize the CME-surrogate ensemble")
    parser.add_argument("--manifest", required=True, help="Path to experiments/cme_surrogate_v1/manifest.csv")
    parser.add_argument("--experiment", default=str(cme_surrogate.default_experiment_dir()), help="Experiment output directory")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing simulations")
    parser.add_argument("--limit", type=int, help="Restrict execution to the first N selected cases")
    parser.add_argument("--resume", action="store_true", help="Run pending cases and rerun failed/incomplete/corrupted cases")
    parser.add_argument("--jobs", type=int, default=1, help="Maximum number of concurrent subprocesses")
    parser.add_argument("--case-id", help="Run or inspect a single case_id")
    parser.add_argument("--split", help="Restrict work to one manifest label; generated designs use 'all'")
    parser.add_argument("--estimate-only", action="store_true", help="Estimate total runtime from pilot results without executing")
    parser.add_argument("--status", action="store_true", help="Write status_summary.csv/json based on the current run_index")
    parser.add_argument("--verify", action="store_true", help="Validate existing outputs and repair run_index.csv")
    parser.add_argument("--new-run", action="store_true", help="Require a new or empty experiment directory, create pending run_index.csv, and begin execution")
    parser.add_argument("--restart-failed", action="store_true", help="Rerun only failed cases")
    parser.add_argument("--restart-incomplete", action="store_true", help="Rerun only incomplete cases")
    parser.add_argument("--restart-corrupted", action="store_true", help="Rerun only corrupted cases")
    parser.add_argument("--restart-stale", action="store_true", help="Rerun only stale cases")
    args = parser.parse_args()

    manifest_path = Path(args.manifest)
    experiment_dir = Path(args.experiment)
    manifest_df = cme_surrogate.load_manifest(manifest_path)
    stale_after_hours = float(cme_surrogate.DEFAULT_DESIGN_CONFIG["stale_after_hours"])

    if args.new_run:
        cme_surrogate.ensure_new_run_target(experiment_dir)
        run_index = cme_surrogate.initialize_run_index(manifest_df, experiment_dir)
    else:
        run_index_path = experiment_dir / "run_index.csv"
        if run_index_path.exists():
            run_index = cme_surrogate.load_run_index(run_index_path)
        else:
            run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)

    if args.status:
        run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
        summary = cme_surrogate.write_status_summary(experiment_dir, run_index)
        print(summary)
        return

    if args.verify:
        run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
        cme_surrogate.write_verification_report(experiment_dir, run_index)
        summary = cme_surrogate.write_status_summary(experiment_dir, run_index)
        print(summary)
        return

    selected = cme_surrogate.select_cases_for_execution(
        run_index,
        resume=args.resume,
        restart_failed=args.restart_failed,
        restart_incomplete=args.restart_incomplete,
        restart_corrupted=args.restart_corrupted,
        restart_stale=args.restart_stale,
        new_run=args.new_run,
        case_id=args.case_id,
        split=args.split,
        limit=args.limit,
    )

    if args.estimate_only:
        pilot_results = load_pilot_results(manifest_path)
        if selected.empty:
            print("estimated_wall_time_s=0")
            return
        resolution = int(manifest_df["production_resolution"].iloc[0])
        estimate_s = cme_surrogate.estimate_runtime_seconds(pilot_results, len(selected), args.jobs, resolution)
        print(f"estimated_wall_time_s={estimate_s}")
        if math.isfinite(estimate_s):
            print(f"estimated_wall_time_h={estimate_s / 3600.0}")
        return

    if selected.empty:
        print("No cases selected.")
        return

    manifest_lookup = manifest_df.set_index("case_id")
    selected_rows = []
    for status_row in selected.to_dict(orient="records"):
        manifest_row = manifest_lookup.loc[status_row["case_id"]].to_dict()
        manifest_row["case_id"] = status_row["case_id"]
        selected_rows.append(manifest_row)
        command = cme_surrogate.build_chimera_command(REPO_ROOT, manifest_row, Path(status_row["run_dir"]))
        print(shlex.join(command))
    if args.dry_run:
        return

    jobs = max(int(args.jobs), 1)
    if jobs == 1:
        for row in selected_rows:
            cme_surrogate.execute_case_worker(REPO_ROOT, experiment_dir, row, stale_after_hours=stale_after_hours)
            run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
    else:
        from concurrent.futures import ThreadPoolExecutor, as_completed

        with ThreadPoolExecutor(max_workers=jobs) as executor:
            futures = [
                executor.submit(cme_surrogate.execute_case_worker, REPO_ROOT, experiment_dir, row, stale_after_hours)
                for row in selected_rows
            ]
            for future in as_completed(futures):
                future.result()
                run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)

    run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
    cme_surrogate.write_status_summary(experiment_dir, run_index)
    cme_surrogate.write_verification_report(experiment_dir, run_index)


if __name__ == "__main__":
    main()
