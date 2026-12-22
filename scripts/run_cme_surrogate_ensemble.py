#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
import os
import shlex
import subprocess
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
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


def detected_physical_cores() -> int | None:
    if sys.platform == "darwin":
        try:
            result = subprocess.run(
                ["sysctl", "-n", "hw.physicalcpu"],
                check=True,
                capture_output=True,
                text=True,
            )
            value = int(result.stdout.strip())
            return value if value > 0 else None
        except (OSError, ValueError, subprocess.SubprocessError):
            return None
    return None


def warn_if_heavy_jobs(jobs: int) -> None:
    available_cpus = os.cpu_count() or 1
    physical_cores = detected_physical_cores()
    cpu_limit = physical_cores if physical_cores is not None else available_cpus
    if jobs <= 4 and jobs <= cpu_limit:
        return
    core_text = (
        f"about {physical_cores} physical core(s)"
        if physical_cores is not None
        else f"about {available_cpus} logical CPU(s)"
    )
    print(
        f"WARNING: requested --jobs {jobs} on a machine with {core_text}. "
        "CHIMERA cases can be CPU- and memory-heavy on this laptop; start with --jobs 1 and use at most --jobs 2 unless you have a specific reason.",
        file=sys.stderr,
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run, verify, and summarize the CME-surrogate ensemble")
    parser.add_argument("--manifest", required=True, help="Path to experiments/cme_surrogate_v1/manifest.csv")
    parser.add_argument("--experiment", default=str(cme_surrogate.default_experiment_dir()), help="Experiment output directory")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing simulations")
    parser.add_argument("--limit", type=int, help="Restrict execution to the first N selected cases")
    parser.add_argument("--resume", action="store_true", help="Run pending cases and rerun failed, terminated, stalled, timeout, incomplete, or corrupted cases")
    parser.add_argument("--jobs", type=int, default=1, help="Maximum number of concurrent subprocesses")
    parser.add_argument("--case-id", help="Run or inspect a single case_id")
    parser.add_argument("--split", help="Restrict work to one manifest label; generated designs use 'all'")
    parser.add_argument("--estimate-only", action="store_true", help="Estimate total runtime from pilot results without executing")
    parser.add_argument("--inspect-running", action="store_true", help="Print heartbeat summaries for active running cases without launching new work")
    parser.add_argument("--status", action="store_true", help="Write status_summary.csv/json based on the current run_index")
    parser.add_argument("--verify", action="store_true", help="Validate existing outputs and repair run_index.csv")
    parser.add_argument("--new-run", action="store_true", help="Require a new or empty experiment directory, create pending run_index.csv, and begin execution")
    parser.add_argument("--live-log", action="store_true", help="Print concise periodic monitor lines while each case runs")
    parser.add_argument("--delete-field-h5-after-postprocess", action="store_true", help="Delete fields.h5 after successful validation and plot generation to save disk space")
    parser.add_argument("--heartbeat-interval", type=float, default=cme_surrogate.DEFAULT_HEARTBEAT_INTERVAL_S, help="Seconds between heartbeat.json updates and live monitor lines")
    parser.add_argument("--hdf5-check-interval", type=float, default=cme_surrogate.DEFAULT_HDF5_CHECK_INTERVAL_S, help="Seconds between lightweight HDF5 progress inspections")
    parser.add_argument("--stall-timeout", type=float, default=cme_surrogate.DEFAULT_STALL_TIMEOUT_S, help="Mark a case stalled after this many seconds with no log/HDF5 progress")
    parser.add_argument("--max-runtime", type=float, default=None, help="Optional wall-clock timeout in seconds for one case; omit to disable")
    parser.add_argument("--on-monitor-failure", choices=("continue", "stop"), default="continue", help="Whether to continue submitting later cases after a stalled/timeout case")
    parser.add_argument("--restart-failed", action="store_true", help="Rerun only failed cases")
    parser.add_argument("--restart-terminated", action="store_true", help="Rerun only terminated cases")
    parser.add_argument("--restart-stalled", action="store_true", help="Rerun only stalled cases")
    parser.add_argument("--restart-timeout", action="store_true", help="Rerun only timeout cases")
    parser.add_argument("--restart-incomplete", action="store_true", help="Rerun only incomplete cases")
    parser.add_argument("--restart-corrupted", action="store_true", help="Rerun only corrupted cases")
    parser.add_argument("--restart-stale", action="store_true", help="Rerun only stale cases")
    args = parser.parse_args()

    manifest_path = Path(args.manifest)
    experiment_dir = Path(args.experiment)
    manifest_df = cme_surrogate.load_manifest(manifest_path)
    stale_after_hours = float(cme_surrogate.DEFAULT_DESIGN_CONFIG["stale_after_hours"])

    run_index_path = experiment_dir / "run_index.csv"
    run_index = cme_surrogate.load_run_index(run_index_path)
    if not args.inspect_running:
        offline = args.status or args.verify or args.estimate_only or args.dry_run
        try:
            cme_surrogate.check_experiment_identity(
                manifest_df, experiment_dir, run_index, None if offline else REPO_ROOT / "chimera"
            )
        except ValueError as exc:
            parser.error(str(exc))

    if args.new_run:
        cme_surrogate.ensure_new_run_target(experiment_dir)
        run_index = cme_surrogate.initialize_run_index(manifest_df, experiment_dir)
    elif not run_index_path.exists():
        run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)

    if args.inspect_running:
        running_summaries = cme_surrogate.inspect_running_cases(
            run_index,
            experiment_dir,
            stall_timeout_s=max(float(args.stall_timeout or 0.0), 0.0),
        )
        if not running_summaries:
            print("No active running cases.")
            return
        for summary in running_summaries:
            print(cme_surrogate.format_running_case_line(summary))
        return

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
        restart_terminated=args.restart_terminated,
        restart_stalled=args.restart_stalled,
        restart_timeout=args.restart_timeout,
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

    jobs = max(int(args.jobs), 1)
    warn_if_heavy_jobs(jobs)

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

    monitor_options = {
        "live_log": args.live_log,
        "delete_field_h5_after_postprocess": args.delete_field_h5_after_postprocess,
        "heartbeat_interval_s": float(args.heartbeat_interval),
        "hdf5_check_interval_s": float(args.hdf5_check_interval),
        "stall_timeout_s": float(args.stall_timeout),
        "max_runtime_s": args.max_runtime,
    }

    stop_requested = False
    if jobs == 1:
        for row in selected_rows:
            result = cme_surrogate.execute_case_worker(
                REPO_ROOT,
                experiment_dir,
                row,
                stale_after_hours=stale_after_hours,
                monitor_options=monitor_options,
            )
            run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
            if args.on_monitor_failure == "stop" and result["status"] in {"stalled", "timeout"}:
                stop_requested = True
                break
    else:
        with ThreadPoolExecutor(max_workers=jobs) as executor:
            row_iter = iter(selected_rows)
            active_futures = {}
            while len(active_futures) < jobs:
                try:
                    row = next(row_iter)
                except StopIteration:
                    break
                future = executor.submit(
                    cme_surrogate.execute_case_worker,
                    REPO_ROOT,
                    experiment_dir,
                    row,
                    stale_after_hours,
                    monitor_options,
                )
                active_futures[future] = row["case_id"]

            while active_futures:
                done, _ = wait(active_futures.keys(), return_when=FIRST_COMPLETED)
                for future in done:
                    active_futures.pop(future, None)
                    result = future.result()
                    if args.on_monitor_failure == "stop" and result["status"] in {"stalled", "timeout"}:
                        stop_requested = True
                    if not stop_requested:
                        try:
                            next_row = next(row_iter)
                        except StopIteration:
                            next_row = None
                        if next_row is not None:
                            next_future = executor.submit(
                                cme_surrogate.execute_case_worker,
                                REPO_ROOT,
                                experiment_dir,
                                next_row,
                                stale_after_hours,
                                monitor_options,
                            )
                            active_futures[next_future] = next_row["case_id"]
                run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
                if stop_requested:
                    break

    run_index = cme_surrogate.rebuild_run_index(manifest_df, experiment_dir, stale_after_hours=stale_after_hours)
    cme_surrogate.write_status_summary(experiment_dir, run_index)
    cme_surrogate.write_verification_report(experiment_dir, run_index)


if __name__ == "__main__":
    main()
