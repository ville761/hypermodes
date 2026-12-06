#!/usr/bin/env python3
"""Cross-platform performance benchmark for hypermodes.

Measures end-to-end runtime across representative solver paths (legacy genus-2
symmetry scan & error certification, Option B dense genus-3 Klein quartic scan &
error certification, and Option B sparse LOBPCG genus-8 Buser scan) so performance
can be compared across OS/hardware (macOS, Linux, Windows) and across git branches
or feature changes.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Callable


REPO_ROOT = Path(__file__).resolve().parent.parent

BOLZA_GEOM = """ell1 = 4.8969048953561515800106198272717
ell2 = 3.0571418389619963225449123695873
ell3 = 3.0571418389619963225449123695873
t1 = 0.5
t2 = 0.0
t3 = 0.0"""

KLEIN_GEOM = """genus = 3
chart_mode = 2
ell(1:6) = 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033
twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 5, 4
pants(:, 3) = 2, 4, 6
pants(:, 4) = 3, 6, 5"""

BUSER_G8_GEOM = """genus = 8
chart_mode = 2
ell(1:21) = 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 3.6, 3.6, 3.6, 3.6, 3.6, 3.6, 3.6, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0
twist(1:21) = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, -0.15, -0.15, -0.15, -0.15, -0.15, -0.15, -0.15
pants(:, 1) = 1, 8, 15
pants(:, 2) = 1, 21, 10
pants(:, 3) = 2, 9, 16
pants(:, 4) = 2, 20, 11
pants(:, 5) = 3, 10, 17
pants(:, 6) = 3, 15, 14
pants(:, 7) = 4, 11, 18
pants(:, 8) = 4, 18, 8
pants(:, 9) = 5, 12, 19
pants(:, 10) = 5, 17, 9
pants(:, 11) = 6, 13, 20
pants(:, 12) = 6, 16, 12
pants(:, 13) = 7, 14, 21
pants(:, 14) = 7, 19, 13"""


def data_lines(text: str) -> list[str]:
    return [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]


def parse_float_tokens(line: str) -> list[float]:
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in line.split()]


def _check_bolza_scan(workdir: Path) -> None:
    eig_path = workdir / "eig.000"
    if not eig_path.exists():
        raise AssertionError("missing eig.000 output")
    rows = [parse_float_tokens(ln) for ln in data_lines(eig_path.read_text(encoding="utf-8"))]
    if len(rows) < 6:
        raise AssertionError(f"expected >= 6 Bolza eigenvalues, got {len(rows)}")
    if abs(rows[0][0] - 3.83888725884221) > 1.0e-5:
        raise AssertionError(f"unexpected Bolza lambda_1={rows[0][0]}")


def _check_bolza_err(workdir: Path) -> None:
    err_path = workdir / "error_estimates"
    if not err_path.exists():
        raise AssertionError("missing error_estimates output")
    rows = [parse_float_tokens(ln) for ln in data_lines(err_path.read_text(encoding="utf-8"))]
    if len(rows) != 6:
        raise AssertionError(f"expected 6 rows in error_estimates, got {len(rows)}")
    for idx, row in enumerate(rows, start=1):
        if len(row) < 2 or not (row[1] < 1.0e-3):
            raise AssertionError(f"row {idx} err_1 check failed: {row}")


def _check_klein_scan(workdir: Path) -> None:
    eig_path = workdir / "eig.000"
    if not eig_path.exists():
        raise AssertionError("missing eig.000 output")
    rows = [parse_float_tokens(ln) for ln in data_lines(eig_path.read_text(encoding="utf-8"))]
    if len(rows) < 2:
        raise AssertionError(f"expected >= 2 Klein quartic eigenvalues, got {len(rows)}")
    if abs(rows[0][0] - 2.67793290666110) > 1.0e-4:
        raise AssertionError(f"unexpected Klein lambda_1={rows[0][0]}")


def _check_klein_err(workdir: Path) -> None:
    err_path = workdir / "error_estimates"
    if not err_path.exists():
        raise AssertionError("missing error_estimates output")
    rows = [parse_float_tokens(ln) for ln in data_lines(err_path.read_text(encoding="utf-8"))]
    if len(rows) != 3:
        raise AssertionError(f"expected 3 rows in error_estimates, got {len(rows)}")
    for idx, row in enumerate(rows, start=1):
        if len(row) < 2 or not (row[1] < 1.0e-2):
            raise AssertionError(f"row {idx} err_1 check failed: {row}")


def _check_buser_scan(workdir: Path) -> None:
    eig_path = workdir / "eig.000"
    if not eig_path.exists():
        raise AssertionError("missing eig.000 output")
    rows = [parse_float_tokens(ln) for ln in data_lines(eig_path.read_text(encoding="utf-8"))]
    if len(rows) < 4:
        raise AssertionError(f"expected >= 4 Buser g=8 eigenvalues, got {len(rows)}")


@dataclass(frozen=True)
class BenchCase:
    name: str
    description: str
    namelist: str
    verify: Callable[[Path], None]
    extra_files: dict[str, str] | None = None


BENCH_CASES: tuple[BenchCase, ...] = (
    BenchCase(
        name="bolza_g2_legacy_scan",
        description="g=2 Bolza legacy symmetry scan (task=1, N=35, lam=3..22)",
        namelist=BOLZA_GEOM
        + """
task = 1
N = 35
nb1 = 20
nr = 10
lam0 = 3.0
lam1 = 22.0
dlam1 = 0.005
dlam2 = 0.1
nsig = 6
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12""",
        verify=_check_bolza_scan,
    ),
    BenchCase(
        name="bolza_g2_legacy_err",
        description="g=2 Bolza legacy error bounds (task=4, N=45, nr=25, 6 eigs)",
        namelist=BOLZA_GEOM
        + """
task = 4
N = 45
nb1 = 30
nr = 25
nsig = 5
sig0 = 0.01
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12""",
        extra_files={
            "eig": "\n".join([
                "3.83888725884221",
                "5.35360134118907",
                "8.24955481520067",
                "14.7262167877888",
                "15.0489161332671",
                "18.6588196272602",
                "",
            ])
        },
        verify=_check_bolza_err,
    ),
    BenchCase(
        name="klein_g3_dense_scan",
        description="g=3 Klein quartic Option B dense SVD (task=1, N=24, lam=2..8)",
        namelist=KLEIN_GEOM
        + """
svd_mode = 1
task = 1
N = 24
nb1 = 20
nr = 10
lam0 = 2.0
lam1 = 8.0
dlam1 = 0.01
dlam2 = 0.1
nsig = 10
nbi = 7
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12""",
        verify=_check_klein_scan,
    ),
    BenchCase(
        name="klein_g3_dense_err",
        description="g=3 Klein quartic Option B error bounds (task=4, N=28, nr=20)",
        namelist=KLEIN_GEOM
        + """
svd_mode = 1
task = 4
N = 28
nb1 = 24
nr = 20
nsig = 10
sig0 = 0.05
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12""",
        extra_files={
            "eig": "\n".join([
                "2.67793290666110",
                "6.62251299473324",
                "10.8691335411998",
                "",
            ])
        },
        verify=_check_klein_err,
    ),
    BenchCase(
        name="buser_g8_sparse_scan",
        description="g=8 Buser S1 Option B sparse LOBPCG (task=1, N=22, lam=0.2..1.5)",
        namelist=BUSER_G8_GEOM
        + """
svd_mode = 2
task = 1
N = 22
nb1 = 18
nr = 10
lam0 = 0.2
lam1 = 1.5
dlam1 = 0.01
dlam2 = 0.2
nsig = 6
nbi = 7
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12""",
        verify=_check_buser_scan,
    ),
)

CASE_MAP = {case.name: case for case in BENCH_CASES}


def resolve_executable(exe_arg: str | None) -> Path:
    if exe_arg:
        path = Path(exe_arg).expanduser().resolve()
    elif os.environ.get("HYPERMODES_BIN"):
        path = Path(os.environ["HYPERMODES_BIN"]).expanduser().resolve()
    else:
        default_name = "hypermodes.exe" if sys.platform.startswith("win") else "hypermodes"
        candidate = REPO_ROOT / default_name
        if not candidate.exists() and (REPO_ROOT / "hypermodes").exists():
            candidate = REPO_ROOT / "hypermodes"
        path = candidate.resolve()

    if not path.exists():
        raise FileNotFoundError(
            f"hypermodes executable not found at {path}. Build it first (make) or pass --exe."
        )
    return path


def detect_cpu_model() -> str:
    sys_name = platform.system()
    if sys_name == "Darwin":
        try:
            out = subprocess.check_output(
                ["sysctl", "-n", "machdep.cpu.brand_string"],
                stderr=subprocess.DEVNULL,
                text=True,
                timeout=3,
            ).strip()
            if out:
                return out
        except Exception:
            pass
    elif sys_name == "Linux":
        cpuinfo = Path("/proc/cpuinfo")
        if cpuinfo.exists():
            try:
                for line in cpuinfo.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if line.lower().startswith(("model name", "hardware", "processor")) and ":" in line:
                        val = line.split(":", 1)[1].strip()
                        if val and not val.isdigit():
                            return val
            except Exception:
                pass
    elif sys_name == "Windows":
        try:
            import winreg  # type: ignore[import-not-found]

            with winreg.OpenKey(
                winreg.HKEY_LOCAL_MACHINE,
                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0",
            ) as key:
                val, _ = winreg.QueryValueEx(key, "ProcessorNameString")
                if isinstance(val, str) and val.strip():
                    return val.strip()
        except Exception:
            pass
        proc_env = os.environ.get("PROCESSOR_IDENTIFIER", "").strip()
        if proc_env:
            return proc_env

    return platform.processor() or "unknown"


def detect_git_info() -> dict[str, str | bool | None]:
    def _git(*args: str) -> str | None:
        try:
            res = subprocess.run(
                ["git", *args],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
                timeout=3,
            )
            if res.returncode == 0:
                return res.stdout.strip()
        except Exception:
            pass
        return None

    branch = _git("branch", "--show-current") or None
    commit = _git("rev-parse", "--short", "HEAD") or None
    dirty_out = _git("status", "--porcelain", "--untracked-files=no")
    dirty = bool(dirty_out) if dirty_out is not None else None
    return {
        "git_branch": branch,
        "git_commit": commit,
        "git_dirty": dirty,
    }


def run_single(
    exe: Path,
    case: BenchCase,
    env: dict[str, str],
) -> tuple[float, int | None]:
    with tempfile.TemporaryDirectory(prefix="hypermodes_bench_") as tmpdir:
        workdir = Path(tmpdir)
        (workdir / "input.dat").write_text(f"&input\n{case.namelist.strip()}\n/\n", encoding="utf-8")
        if case.extra_files:
            for fname, content in case.extra_files.items():
                (workdir / fname).write_text(content, encoding="utf-8")

        t0 = time.perf_counter()
        proc = subprocess.run(
            [str(exe)],
            cwd=workdir,
            env=env,
            capture_output=True,
            text=True,
        )
        elapsed = time.perf_counter() - t0
        if proc.returncode != 0:
            raise RuntimeError(
                f"Benchmark case '{case.name}' failed (exit {proc.returncode}):\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        case.verify(workdir)

        m = re.search(r"\bthreads\s*=\s*(\d+)", proc.stdout)
        threads = int(m.group(1)) if m else None
        return elapsed, threads


def format_speedup(ratio: float) -> str:
    if ratio >= 1.005:
        return f"{ratio:5.2f}x faster"
    if ratio <= 0.995:
        inv = 1.0 / ratio if ratio > 0.0 else float("inf")
        return f"{ratio:5.2f}x ({inv:.2f}x slower)"
    return " 1.00x (same)"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the hypermodes cross-platform benchmark suite."
    )
    parser.add_argument(
        "--repeats",
        type=int,
        default=3,
        help="Measured iterations per case (default: 3).",
    )
    parser.add_argument(
        "--warmup",
        type=int,
        default=1,
        help="Unmeasured warmup iterations per case (default: 1).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Set OMP_NUM_THREADS for all runs (default: OpenMP default).",
    )
    parser.add_argument(
        "--exe",
        default=None,
        help="Path to hypermodes executable (default: ./hypermodes[.exe] or HYPERMODES_BIN).",
    )
    parser.add_argument(
        "--cases",
        nargs="+",
        choices=list(CASE_MAP.keys()),
        default=None,
        help="Subset of benchmark cases to run.",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List available benchmark cases and exit.",
    )
    parser.add_argument(
        "--save",
        type=Path,
        default=None,
        help="Save benchmark results and system metadata to a JSON file.",
    )
    parser.add_argument(
        "--compare",
        type=Path,
        default=None,
        help="Compare current timings against a saved JSON baseline file.",
    )
    parser.add_argument(
        "--label",
        default=None,
        help="Optional human-readable label stored with --save and printed in headers.",
    )
    args = parser.parse_args(argv)
    if args.repeats < 1:
        parser.error("--repeats must be >= 1")
    if args.warmup < 0:
        parser.error("--warmup must be >= 0")
    if args.threads is not None and args.threads < 1:
        parser.error("--threads must be >= 1")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    if args.list:
        print("Available hypermodes benchmark cases:")
        for case in BENCH_CASES:
            print(f"  {case.name:<24s}  {case.description}")
        return 0

    exe = resolve_executable(args.exe)
    selected_names = args.cases or [case.name for case in BENCH_CASES]
    selected_cases = [CASE_MAP[name] for name in selected_names]

    env = os.environ.copy()
    if args.threads is not None:
        env["OMP_NUM_THREADS"] = str(args.threads)

    git_info = detect_git_info()
    cpu_model = detect_cpu_model()
    os_str = f"{platform.system()} {platform.release()} ({platform.machine()})"

    print("hypermodes benchmark")
    if args.label:
        print(f"  label   : {args.label}")
    print(f"  exe     : {exe}")
    print(f"  system  : {os_str}")
    print(f"  cpu     : {cpu_model} ({os.cpu_count() or '?'} logical cores)")
    if git_info["git_commit"]:
        dirty_tag = " (dirty)" if git_info["git_dirty"] else ""
        print(f"  git     : {git_info['git_branch'] or 'detached'} @ {git_info['git_commit']}{dirty_tag}")
    print(f"  config  : warmup={args.warmup}, repeats={args.repeats}, omp_threads={args.threads or 'default'}")
    print()

    detected_threads: int | None = None
    results: dict[str, dict[str, object]] = {}

    header = f"{'Case':<24s}  {'Median':>8s}  {'Min':>8s}  {'Max':>8s}  Description"
    print(header)
    print("-" * len(header) + "-----------------------------------------")

    for case in selected_cases:
        for _ in range(args.warmup):
            _, thr = run_single(exe, case, env)
            if detected_threads is None and thr is not None:
                detected_threads = thr

        samples: list[float] = []
        for _ in range(args.repeats):
            dt, thr = run_single(exe, case, env)
            samples.append(dt)
            if detected_threads is None and thr is not None:
                detected_threads = thr

        med = statistics.median(samples)
        lo = min(samples)
        hi = max(samples)
        results[case.name] = {
            "description": case.description,
            "samples_s": [round(x, 6) for x in samples],
            "median_s": round(med, 6),
            "min_s": round(lo, 6),
            "max_s": round(hi, 6),
        }
        print(f"{case.name:<24s}  {med:7.3f}s  {lo:7.3f}s  {hi:7.3f}s  {case.description}")

    total_median = sum(float(results[name]["median_s"]) for name in selected_names)
    print("-" * (len(header) + 41))
    print(f"{'TOTAL (sum of medians)':<24s}  {total_median:7.3f}s  (threads used by binary: {detected_threads or 'unknown'})")

    payload = {
        "schema_version": 1,
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "label": args.label,
        "exe": str(exe),
        "environment": {
            "os": f"{platform.system()} {platform.release()}",
            "machine": platform.machine(),
            "cpu": cpu_model,
            "cpu_count": os.cpu_count(),
            "omp_threads": detected_threads,
            "python": platform.python_version(),
            **git_info,
        },
        "config": {
            "warmup": args.warmup,
            "repeats": args.repeats,
            "requested_threads": args.threads,
        },
        "total_median_s": round(total_median, 6),
        "cases": results,
    }

    if args.save is not None:
        save_path = args.save
        save_path.parent.mkdir(parents=True, exist_ok=True)
        save_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"\nSaved benchmark results to {save_path}")

    if args.compare is not None:
        base = json.loads(args.compare.read_text(encoding="utf-8"))
        base_cases = base.get("cases", {})
        base_env = base.get("environment", {})
        base_label = base.get("label") or f"{base_env.get('os', '?')} / {base_env.get('cpu', '?')}"
        base_meta = ", ".join(
            part
            for part in [
                base_label,
                f"threads={base_env.get('omp_threads')}" if base_env.get("omp_threads") else "",
                f"{base_env.get('git_branch')}@{base_env.get('git_commit')}" if base_env.get("git_commit") else "",
            ]
            if part
        )

        print(f"\nComparison vs baseline ({args.compare}: {base_meta})")
        cmp_header = f"{'Case':<24s}  {'Base':>8s}  {'Curr':>8s}  {'Delta':>8s}  Speedup (base/curr)"
        print(cmp_header)
        print("-" * (len(cmp_header) + 6))

        shared_ratios: list[float] = []
        base_shared_total = 0.0
        curr_shared_total = 0.0

        for name in selected_names:
            if name not in base_cases:
                curr_med = float(results[name]["median_s"])
                print(f"{name:<24s}  {'N/A':>8s}  {curr_med:7.3f}s  {'N/A':>8s}  not in baseline")
                continue
            base_med = float(base_cases[name]["median_s"])
            curr_med = float(results[name]["median_s"])
            ratio = base_med / curr_med if curr_med > 0 else float("inf")
            pct = 100.0 * (curr_med - base_med) / base_med if base_med > 0 else 0.0
            shared_ratios.append(ratio)
            base_shared_total += base_med
            curr_shared_total += curr_med
            print(f"{name:<24s}  {base_med:7.3f}s  {curr_med:7.3f}s  {pct:+7.1f}%  {format_speedup(ratio)}")

        if shared_ratios:
            print("-" * (len(cmp_header) + 6))
            total_ratio = base_shared_total / curr_shared_total if curr_shared_total > 0 else float("inf")
            total_pct = 100.0 * (curr_shared_total - base_shared_total) / base_shared_total if base_shared_total > 0 else 0.0
            geomean = math.exp(sum(math.log(r) for r in shared_ratios) / len(shared_ratios))
            print(
                f"{'TOTAL (shared cases)':<24s}  {base_shared_total:7.3f}s  {curr_shared_total:7.3f}s  "
                f"{total_pct:+7.1f}%  {format_speedup(total_ratio)} (geomean {geomean:.2f}x)"
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
