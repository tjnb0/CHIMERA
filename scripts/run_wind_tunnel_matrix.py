#!/usr/bin/env python3
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path


LARGE_CASES = [
    "large_baseline",
    "large_subsonic",
    "large_supersonic",
    "large_low_chi",
    "large_high_chi",
    "large_strong_field",
    "large_weak_field",
    "large_static_control",
    "large_magnetic_parallel",
    "large_hydrodynamic_control",
]


def build_run_specs():
    specs = [{"case": case_name, "resolution": 128, "seed": 0} for case_name in LARGE_CASES]
    specs.append({"case": "large_baseline", "resolution": 256, "seed": 0})
    return specs


def run_spec(repo_root, output_root, spec):
    case_name = spec["case"]
    resolution = spec["resolution"]
    run_dir = output_root / "runs" / f"{case_name}_N{resolution}"
    run_dir.mkdir(parents=True, exist_ok=True)

    h5_name = f"{case_name}_N{resolution}.h5"
    log_path = run_dir / "run.log"
    metadata_path = run_dir / "run_metadata.json"
    h5_path = run_dir / h5_name

    cmd = [
        str(repo_root / "chimera"),
        "6",
        str(resolution),
        str(spec["seed"]),
        str(run_dir) + "/",
        h5_name,
        f"wind_case={case_name}",
    ]
    print("COMMAND:", " ".join(cmd), flush=True)

    start = time.perf_counter()
    completed = subprocess.run(
        cmd,
        cwd=str(repo_root),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    elapsed = time.perf_counter() - start

    log_path.write_text(completed.stdout)
    metadata_path.write_text(json.dumps({
        "case": case_name,
        "resolution": resolution,
        "elapsed_seconds": elapsed,
        "returncode": completed.returncode,
        "command": cmd,
    }, indent=2) + "\n")

    record = {
        "case": case_name,
        "resolution": resolution,
        "seed": spec["seed"],
        "command": cmd,
        "elapsed_seconds": elapsed,
        "returncode": completed.returncode,
        "status": "ok" if completed.returncode == 0 else "failed",
        "run_dir": str(run_dir),
        "h5_path": str(h5_path),
        "log_path": str(log_path),
        "metadata_path": str(metadata_path),
    }
    if completed.returncode != 0:
        raise RuntimeError(f"{case_name} N={resolution} failed; see {log_path}")
    if not h5_path.exists():
        raise RuntimeError(f"{case_name} N={resolution} did not produce {h5_path}")
    return record


def main():
    parser = argparse.ArgumentParser(description="Run the explicit expanded wind-tunnel matrix")
    parser.add_argument(
        "--output-dir",
        default="outputs/expanded_wind_tunnel/matrix",
        help="Directory where matrix runs, logs, and manifest are written",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[1]
    output_root = Path(args.output_dir)
    output_root.mkdir(parents=True, exist_ok=True)
    manifest_path = output_root / "manifest.json"

    manifest = {"runs": []}
    for spec in build_run_specs():
        record = run_spec(repo_root, output_root, spec)
        manifest["runs"].append(record)
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    print(f"Wrote manifest to {manifest_path}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
