#!/usr/bin/env python3
"""Run the C++ test runners one after the other on the same dataset.

Default order: lsom (ALPS), ssom_mm (PRISM), ssom_icp (Direct-RTR),
ssom_procrustes (BCD-Procrustes). Each runner is started from the build
directory with its own cfg file, exactly as when run by hand:

    cd build && ./run_lsom_tests -cfg ../cfg/run_lsom_tests.cfg [overrides]

Before starting, the script checks that the executables exist, that every
instance of the dataset has ssom_x_starts.csv with enough starting points, and
that numTestsPerInstance is the same for all methods (use --num-tests to force
one value). The output of each runner goes to its own log file.

Usage (from the repository root):
    python3 app/run_all_cpp_tests.py --num-tests 10
    python3 app/run_all_cpp_tests.py --methods ssom_icp ssom_procrustes
    python3 app/run_all_cpp_tests.py --dry-run

The full run takes hours: start it inside tmux/screen or with nohup, e.g.
    nohup python3 app/run_all_cpp_tests.py --num-tests 10 > run_all.out 2>&1 &
"""

import argparse
import datetime
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

# method key -> (executable, cfg file, paper name)
METHODS = {
    "lsom": ("run_lsom_tests", "run_lsom_tests.cfg", "ALPS"),
    "ssom_mm": ("run_ssom_tests_mm", "run_ssom_tests_mm.cfg", "PRISM"),
    "ssom_icp": ("run_ssom_tests_icp", "run_ssom_tests_icp.cfg", "Direct-RTR"),
    "ssom_procrustes": ("run_ssom_tests_procrustes", "run_ssom_tests_procrustes.cfg", "BCD-Procrustes"),
}
DEFAULT_ORDER = ["lsom", "ssom_mm", "ssom_icp", "ssom_procrustes"]


def read_cfg(cfg_path):
    """Return the "name value" pairs of a rofl cfg file (comments skipped)."""
    params = {}
    for line in cfg_path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        params[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
    return params


def resolve_from_build(path_str, build_dir):
    """Paths in the cfg files are relative to the build directory."""
    p = Path(path_str)
    return p if p.is_absolute() else (build_dir / p).resolve()


def count_starts(starts_file):
    """Number of starting points (columns) in ssom_x_starts.csv."""
    with open(starts_file) as f:
        first = f.readline().strip()
    return len(first.split(",")) if first else 0


def fmt_duration(seconds):
    return str(datetime.timedelta(seconds=int(seconds)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--methods", nargs="+", choices=list(METHODS), default=DEFAULT_ORDER,
                        help="methods to run, in this order (default: %(default)s)")
    parser.add_argument("--build-dir", type=Path, default=REPO_ROOT / "build",
                        help="directory containing the executables (default: %(default)s)")
    parser.add_argument("--num-tests", type=int, default=None,
                        help="override numTestsPerInstance for all methods")
    parser.add_argument("--in", dest="dataset", default=None,
                        help="override the dataset folder for all methods (relative to the build dir)")
    parser.add_argument("--archive-old", action="store_true",
                        help="move existing contents of each results folder to results_archive/ before running")
    parser.add_argument("--stop-on-error", action="store_true",
                        help="stop at the first runner that fails (default: continue with the next one)")
    parser.add_argument("--dry-run", action="store_true",
                        help="run the checks and print the commands without executing them")
    args = parser.parse_args()

    build_dir = args.build_dir.resolve()
    cfg_dir = REPO_ROOT / "cfg"
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    log_dir = REPO_ROOT / "logs" / f"cpp_tests_{stamp}"

    # ---------------- preflight checks ----------------
    errors, warnings = [], []
    plan = []  # (key, cmd, log_file, results_dir)
    datasets, num_tests = set(), {}

    for key in args.methods:
        exe_name, cfg_name, paper_name = METHODS[key]
        exe = build_dir / exe_name
        cfg = cfg_dir / cfg_name
        if not exe.is_file():
            errors.append(f"[{key}] executable not found: {exe} (build first)")
        if not cfg.is_file():
            errors.append(f"[{key}] cfg file not found: {cfg}")
            continue
        params = read_cfg(cfg)

        dataset = args.dataset or params.get("in", "")
        datasets.add(str(resolve_from_build(dataset, build_dir)))
        n_tests = args.num_tests if args.num_tests is not None else int(params.get("numTestsPerInstance", "0"))
        num_tests[key] = n_tests
        if params.get("readStartingPtFromFile", "0") not in ("1", "true"):
            warnings.append(f"[{key}] readStartingPtFromFile is not 1: starts will be random, "
                            "not the ones shared with MATLAB")
        results_dir = resolve_from_build(params.get("resultsBasePath", f"../results_{key}/"), build_dir)

        cmd = [f"./{exe_name}", "-cfg", str(Path("..") / "cfg" / cfg_name)]
        if args.dataset:
            cmd += ["-in", args.dataset]
        if args.num_tests is not None:
            cmd += ["-numTestsPerInstance", str(args.num_tests)]
        plan.append((key, paper_name, cmd, log_dir / f"{key}.log", results_dir))

    if len(datasets) > 1:
        errors.append("the methods use different datasets: " + ", ".join(sorted(datasets)))
    if len(set(num_tests.values())) > 1:
        warnings.append("numTestsPerInstance differs between methods: "
                        + ", ".join(f"{k}={v}" for k, v in num_tests.items())
                        + " (use --num-tests to align them; the plot script assumes one value)")

    for dataset in datasets:
        dpath = Path(dataset)
        if not dpath.is_dir():
            errors.append(f"dataset folder not found: {dpath}")
            continue
        instances = sorted(p for p in dpath.iterdir() if p.is_dir())
        if not instances:
            errors.append(f"dataset folder is empty: {dpath}")
        needed = max(num_tests.values(), default=0)
        for inst in instances:
            starts = inst / "ssom_x_starts.csv"
            if not starts.is_file():
                errors.append(f"missing {starts} (regenerate the dataset)")
            elif count_starts(starts) < needed:
                errors.append(f"{starts} has {count_starts(starts)} starting points, {needed} needed")
        print(f"Dataset: {dpath} ({len(instances)} instances)")

    for key, _, _, _, results_dir in plan:
        if results_dir.is_dir() and any(results_dir.iterdir()) and not args.archive_old:
            warnings.append(f"[{key}] {results_dir} is not empty: old and new results will be mixed "
                            "(use --archive-old or move them by hand)")

    for w in warnings:
        print("WARNING:", w)
    if errors:
        for e in errors:
            print("ERROR:", e)
        sys.exit(1)

    print("\nPlan:")
    for key, paper_name, cmd, log_file, results_dir in plan:
        print(f"  {key:16s} ({paper_name}): cd {build_dir} && {' '.join(cmd)}")
        print(f"  {'':16s}  log: {log_file}  results: {results_dir}")
    if args.dry_run:
        return

    # ---------------- archive old results ----------------
    if args.archive_old:
        for key, _, _, _, results_dir in plan:
            if results_dir.is_dir() and any(results_dir.iterdir()):
                dest = REPO_ROOT / "results_archive" / f"{results_dir.name}_{stamp}"
                dest.mkdir(parents=True)
                for item in results_dir.iterdir():
                    shutil.move(str(item), str(dest / item.name))
                print(f"Archived {results_dir} -> {dest}")

    # ---------------- run ----------------
    log_dir.mkdir(parents=True, exist_ok=True)
    summary = []
    current = {"proc": None}

    def on_signal(signum, _frame):
        proc = current["proc"]
        if proc is not None and proc.poll() is None:
            print(f"\nSignal {signum}: stopping {proc.args[0]}")
            proc.terminate()
        sys.exit(130)

    signal.signal(signal.SIGINT, on_signal)
    signal.signal(signal.SIGTERM, on_signal)

    total_start = time.time()
    for key, paper_name, cmd, log_file, results_dir in plan:
        results_dir.mkdir(parents=True, exist_ok=True)
        started = datetime.datetime.now()
        print(f"\n[{started:%Y-%m-%d %H:%M:%S}] {key} ({paper_name}) started, log: {log_file}", flush=True)
        t0 = time.time()
        with open(log_file, "w") as log:
            log.write(f"# cwd: {build_dir}\n# cmd: {' '.join(cmd)}\n# started: {started}\n\n")
            log.flush()
            current["proc"] = subprocess.Popen(cmd, cwd=build_dir, stdout=log, stderr=subprocess.STDOUT)
            ret = current["proc"].wait()
            current["proc"] = None
        elapsed = time.time() - t0
        status = "OK" if ret == 0 else f"FAILED (exit code {ret})"
        print(f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] {key} {status} after {fmt_duration(elapsed)}",
              flush=True)
        summary.append((key, paper_name, status, elapsed))
        if ret != 0:
            print(f"  see the end of {log_file}")
            if args.stop_on_error:
                break

    lines = [f"{k:16s} {p:15s} {s:28s} {fmt_duration(t)}" for k, p, s, t in summary]
    lines.append(f"total: {fmt_duration(time.time() - total_start)}")
    (log_dir / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\nSummary:\n" + "\n".join(lines))
    sys.exit(0 if all(s == "OK" for _, _, s, _ in summary) else 1)


if __name__ == "__main__":
    main()
