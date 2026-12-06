"""Safe CLI command construction and asynchronous, cancellable job runner for hypermodes."""

from __future__ import annotations

import math
import os
import queue
import shlex
import signal
import subprocess
import threading
import time
import uuid
from pathlib import Path
from typing import Any


# Allowed CLI flags matching src/main.F90 handle_cli_option
ALLOWED_INT_FLAGS = {
    "task": "--task",
    "N": "--N",
    "nb1": "--nb1",
    "nr": "--nr",
    "nsig": "--nsig",
    "nbi": "--nbi",
    "genus": "--genus",
    "chart_mode": "--chart-mode",
    "svd_mode": "--svd-mode",
}

ALLOWED_FLOAT_FLAGS = {
    "lam0": "--lam0",
    "lam1": "--lam1",
    "dlam1": "--dlam1",
    "dlam2": "--dlam2",
    "sig0": "--sig0",
    "target_err": "--target-err",
    "rtol": "--rtol",
    "atol": "--atol",
    "dl": "--dl",
    "ell1": "--ell1",
    "ell2": "--ell2",
    "ell3": "--ell3",
    "t1": "--t1",
    "t2": "--t2",
    "t3": "--t3",
    "rc": "--rc",
}

ALLOWED_BOOL_FLAGS = {
    "bisec": "--bisec",
    "tans": "--tans",
}

ALLOWED_STR_FLAGS = {
    "ouf": "--ouf",
    "ouf2": "--ouf2",
    "ouf3": "--ouf3",
    "ouf4": "--ouf4",
}

ALL_ALLOWED_FLAGS = (
    set(ALLOWED_INT_FLAGS)
    | set(ALLOWED_FLOAT_FLAGS)
    | set(ALLOWED_BOOL_FLAGS)
    | set(ALLOWED_STR_FLAGS)
)


def _check_safe_token(val: str, name: str) -> str:
    if "\x00" in val or "\n" in val or "\r" in val:
        raise ValueError(f"Unsafe control character in {name}.")
    return val


def build_cli_command(
    binary: Path | str,
    input_path: Path | str | None = None,
    overrides: dict[str, Any] | None = None,
) -> list[str]:
    """Build a safe argv list for ./hypermodes without any shell string concatenation."""
    bin_str = _check_safe_token(str(binary), "binary")
    cmd: list[str] = [bin_str]

    if input_path is not None and str(input_path).strip() != "":
        cmd.append(_check_safe_token(str(input_path), "input_path"))

    if overrides:
        for key, raw_val in overrides.items():
            if raw_val is None or (isinstance(raw_val, str) and raw_val.strip() == ""):
                continue
            if key not in ALL_ALLOWED_FLAGS:
                raise ValueError(f"Unsupported CLI override flag: {key!r}")
            if key in ALLOWED_INT_FLAGS:
                ival = int(raw_val)
                cmd.extend([ALLOWED_INT_FLAGS[key], str(ival)])
            elif key in ALLOWED_FLOAT_FLAGS:
                fval = float(raw_val)
                if not math.isfinite(fval):
                    raise ValueError(f"Non-finite float value for {key}: {raw_val!r}")
                cmd.extend([ALLOWED_FLOAT_FLAGS[key], f"{fval:.15g}"])
            elif key in ALLOWED_BOOL_FLAGS:
                bval = bool(raw_val)
                cmd.extend([ALLOWED_BOOL_FLAGS[key], "true" if bval else "false"])
            elif key in ALLOWED_STR_FLAGS:
                sval = _check_safe_token(str(raw_val).strip(), key)
                if not sval or len(sval) > 100:
                    raise ValueError(f"Invalid string value for {key}: {raw_val!r}")
                cmd.extend([ALLOWED_STR_FLAGS[key], sval])
    return cmd


def build_process_env(omp_threads: int | None = None) -> tuple[dict[str, str], dict[str, str]]:
    """Build subprocess environment dict and human-readable env override dict."""
    env = os.environ.copy()
    env_overrides: dict[str, str] = {}
    if omp_threads is not None and str(omp_threads).strip() != "":
        n_threads = int(omp_threads)
        if n_threads < 1:
            raise ValueError(f"OMP_NUM_THREADS must be >= 1 (got {n_threads}).")
        env["OMP_NUM_THREADS"] = str(n_threads)
        env_overrides["OMP_NUM_THREADS"] = str(n_threads)
    return env, env_overrides


def format_cli_preview(cmd: list[str], env_overrides: dict[str, str] | None = None) -> str:
    """Format an argv list + env overrides into a shell-escaped preview string (display only)."""
    parts: list[str] = []
    if env_overrides:
        for k, v in env_overrides.items():
            parts.append(f"{k}={shlex.quote(str(v))}")
    parts.extend(shlex.quote(arg) for arg in cmd)
    return " ".join(parts)


def build_spectral_det_command(
    python_exe: Path | str,
    script_path: Path | str,
    eig_file: Path | str,
    genus: int,
    fmt: str = "eig",
    sig_tol: float = 1.0e-3,
    gap_min: float = 20.0,
    t0: float | None = None,
    t0_min: float = 0.05,
    t0_max: float = 0.45,
    sweep: bool = True,
    tail_correct: bool = True,
    systole: float | None = None,
) -> list[str]:
    """Build a safe argv list for scripts/spectral_determinant.py without shell concatenation."""
    g = int(genus)
    if g < 2 or g > 20:
        raise ValueError(f"genus must be between 2 and 20 (got {g}).")
    if fmt not in ("eig", "pairs"):
        raise ValueError(f"format must be 'eig' or 'pairs' (got {fmt!r}).")

    def _pos_float(val: float, name: str) -> float:
        f = float(val)
        if not math.isfinite(f) or f <= 0.0:
            raise ValueError(f"{name} must be a finite positive number (got {val!r}).")
        return f

    sig_t = _pos_float(sig_tol, "sig_tol")
    gap_m = _pos_float(gap_min, "gap_min")
    t_lo = _pos_float(t0_min, "t0_min")
    t_hi = _pos_float(t0_max, "t0_max")
    if t_hi <= t_lo:
        raise ValueError(f"t0_max ({t_hi}) must be > t0_min ({t_lo}).")

    cmd: list[str] = [
        _check_safe_token(str(python_exe), "python_exe"),
        _check_safe_token(str(script_path), "script_path"),
        _check_safe_token(str(eig_file), "eig_file"),
        "--genus", str(g),
        "--format", fmt,
        "--sig-tol", f"{sig_t:.12g}",
        "--gap-min", f"{gap_m:.12g}",
        "--t0-min", f"{t_lo:.12g}",
        "--t0-max", f"{t_hi:.12g}",
    ]
    if t0 is not None and str(t0).strip() != "":
        t_val = _pos_float(float(t0), "t0")
        cmd.extend(["--t0", f"{t_val:.12g}"])
    if sweep:
        cmd.append("--sweep")
    if tail_correct:
        cmd.append("--tail-correct")
    if systole is not None and str(systole).strip() != "":
        sys_val = _pos_float(float(systole), "systole")
        cmd.extend(["--systole", f"{sys_val:.12g}"])
    return cmd


class RunJob:
    """Represents a single asynchronous, cancellable hypermodes process execution."""

    def __init__(
        self,
        run_id: str,
        work_dir: Path,
        config: dict[str, Any],
        cmd: list[str],
        cli_preview: str,
        kind: str = "solve",
    ) -> None:
        self.run_id = run_id
        self.work_dir = work_dir
        self.config = config
        self.cmd = list(cmd)
        self.cli_preview = cli_preview
        self.kind = kind
        self.status = "starting"
        self.exit_code: int | None = None
        self.events: list[dict[str, Any]] = []
        self.stdout_lines: list[str] = []
        self.stderr_lines: list[str] = []
        self.warnings: list[str] = []
        self.started_at = time.time()
        self.finished_at: float | None = None
        self.process: subprocess.Popen[str] | None = None
        self.lock = threading.Lock()
        self._done_event = threading.Event()
        self._subscribers: list[queue.Queue[dict[str, Any] | None]] = []

    def append_event(self, stream: str, line: str) -> None:
        text = line.rstrip("\r\n")
        with self.lock:
            seq = len(self.events)
            evt = {
                "seq": seq,
                "stream": stream,
                "text": text,
                "ts": time.time() - self.started_at,
            }
            self.events.append(evt)
            if stream == "stdout":
                self.stdout_lines.append(text)
            elif stream == "stderr":
                self.stderr_lines.append(text)
                if text.strip():
                    self.warnings.append(text.strip())
            for q in list(self._subscribers):
                try:
                    q.put_nowait(evt)
                except queue.Full:
                    pass

    def mark_finished(self, exit_code: int, status_override: str | None = None) -> None:
        with self.lock:
            self.exit_code = exit_code
            if status_override:
                self.status = status_override
            elif self.status != "cancelled":
                self.status = "completed" if exit_code == 0 else "failed"
            self.finished_at = time.time()
            done_evt = {
                "type": "done",
                "status": self.status,
                "exit_code": self.exit_code,
                "elapsed": self.finished_at - self.started_at,
                "total_events": len(self.events),
                "warnings": list(self.warnings),
            }
            for q in list(self._subscribers):
                try:
                    q.put_nowait(done_evt)
                    q.put_nowait(None)
                except queue.Full:
                    pass
        self._done_event.set()

    def subscribe(self, since: int = 0) -> tuple[list[dict[str, Any]], queue.Queue[dict[str, Any] | None], bool]:
        q: queue.Queue[dict[str, Any] | None] = queue.Queue(maxsize=4096)
        with self.lock:
            backlog = self.events[since:]
            already_done = self._done_event.is_set()
            if not already_done:
                self._subscribers.append(q)
        return backlog, q, already_done

    def unsubscribe(self, q: queue.Queue[dict[str, Any] | None]) -> None:
        with self.lock:
            if q in self._subscribers:
                self._subscribers.remove(q)

    def wait(self, timeout: float | None = None) -> bool:
        return self._done_event.wait(timeout=timeout)

    def stdout_text(self) -> str:
        with self.lock:
            return "\n".join(self.stdout_lines)

    def stderr_text(self) -> str:
        with self.lock:
            return "\n".join(self.stderr_lines)

    def snapshot(self, since: int = 0) -> dict[str, Any]:
        with self.lock:
            evts = self.events[since:]
            return {
                "run_id": self.run_id,
                "kind": self.kind,
                "work_dir": str(self.work_dir),
                "cli_preview": self.cli_preview,
                "status": self.status,
                "exit_code": self.exit_code,
                "events": evts,
                "logs": [e["text"] for e in evts],
                "total_logs": len(self.events),
                "warnings": list(self.warnings),
                "elapsed": (self.finished_at or time.time()) - self.started_at,
                "task": self.config.get("task"),
                "genus": self.config.get("genus"),
            }


def _terminate_process_tree(proc: subprocess.Popen[str]) -> None:
    """Terminate a process (and its POSIX process group), escalating to SIGKILL if needed."""
    if proc.poll() is not None:
        return
    try:
        if os.name == "posix":
            os.killpg(proc.pid, signal.SIGTERM)
        else:
            proc.terminate()
    except ProcessLookupError:
        return
    except Exception:
        try:
            proc.terminate()
        except Exception:
            return

    def _escalate() -> None:
        deadline = time.time() + 2.5
        while time.time() < deadline:
            if proc.poll() is not None:
                return
            time.sleep(0.05)
        if proc.poll() is None:
            try:
                if os.name == "posix":
                    os.killpg(proc.pid, signal.SIGKILL)
                else:
                    proc.kill()
            except Exception:
                pass

    threading.Thread(target=_escalate, daemon=True).start()


class JobManager:
    """Thread-safe manager for asynchronous hypermodes subprocesses."""

    def __init__(self, runs_dir: Path) -> None:
        self.runs_dir = runs_dir
        self._jobs: dict[str, RunJob] = {}
        self._lock = threading.Lock()

    def get(self, run_id: str) -> RunJob | None:
        with self._lock:
            return self._jobs.get(run_id)

    def launch(
        self,
        binary: Path,
        work_dir: Path,
        input_filename: str,
        input_text: str,
        config: dict[str, Any],
        cli_overrides: dict[str, Any] | None = None,
        omp_threads: int | None = None,
        kind: str = "solve",
        run_id: str | None = None,
    ) -> RunJob:
        work_dir.mkdir(parents=True, exist_ok=True)
        input_path = work_dir / input_filename
        input_path.write_text(input_text, encoding="utf-8")

        cmd = build_cli_command(binary, input_path, overrides=cli_overrides)
        env, env_overrides = build_process_env(omp_threads=omp_threads)
        display_cmd = build_cli_command(Path(f"./{binary.name}"), Path(input_filename), overrides=cli_overrides)
        cli_preview = format_cli_preview(display_cmd, env_overrides=env_overrides)

        rid = run_id or uuid.uuid4().hex[:10]
        job = RunJob(rid, work_dir, config, cmd, cli_preview, kind=kind)
        with self._lock:
            self._jobs[rid] = job

        def _read_stream(stream_obj: Any, stream_name: str) -> None:
            if stream_obj is None:
                return
            try:
                for line in stream_obj:
                    job.append_event(stream_name, line)
            except Exception:
                pass
            finally:
                try:
                    stream_obj.close()
                except Exception:
                    pass

        def _worker() -> None:
            try:
                popen_kwargs: dict[str, Any] = {
                    "cwd": str(work_dir),
                    "env": env,
                    "stdout": subprocess.PIPE,
                    "stderr": subprocess.PIPE,
                    "text": True,
                    "bufsize": 1,
                }
                if os.name == "posix":
                    popen_kwargs["start_new_session"] = True

                proc = subprocess.Popen(cmd, **popen_kwargs)
                with job.lock:
                    job.process = proc
                    if job.status == "cancelled":
                        _terminate_process_tree(proc)
                    else:
                        job.status = "running"

                t_out = threading.Thread(target=_read_stream, args=(proc.stdout, "stdout"), daemon=True)
                t_err = threading.Thread(target=_read_stream, args=(proc.stderr, "stderr"), daemon=True)
                t_out.start()
                t_err.start()

                rc = proc.wait()
                t_out.join(timeout=2.0)
                t_err.join(timeout=2.0)
                job.mark_finished(rc)
            except Exception as exc:
                job.append_event("stderr", f"Server error launching hypermodes: {exc}")
                job.mark_finished(-1, status_override="failed")

        threading.Thread(target=_worker, daemon=True).start()
        return job

    def cancel(self, run_id: str) -> bool:
        job = self.get(run_id)
        if not job:
            return False
        with job.lock:
            if job.status in ("completed", "failed", "cancelled"):
                return True
            job.status = "cancelled"
            proc = job.process
        if proc is not None:
            _terminate_process_tree(proc)
        return True

    def cancel_kind(self, kind: str) -> None:
        with self._lock:
            targets = [
                j.run_id for j in self._jobs.values()
                if j.kind == kind and j.status in ("starting", "running")
            ]
        for rid in targets:
            self.cancel(rid)

    def shutdown(self) -> None:
        with self._lock:
            active_ids = [
                j.run_id for j in self._jobs.values()
                if j.status in ("starting", "running")
            ]
        for rid in active_ids:
            self.cancel(rid)

    def list_runs(self, limit: int = 25) -> list[dict[str, Any]]:
        """List recent solve runs from memory and .gui_runs/ directory."""
        seen: dict[str, dict[str, Any]] = {}
        with self._lock:
            for j in self._jobs.values():
                if j.kind != "solve":
                    continue
                seen[str(j.work_dir.resolve())] = {
                    "run_id": j.run_id,
                    "work_dir": str(j.work_dir),
                    "status": j.status,
                    "exit_code": j.exit_code,
                    "task": j.config.get("task"),
                    "genus": j.config.get("genus"),
                    "mtime": j.finished_at or j.started_at,
                }

        if self.runs_dir.is_dir():
            for child in self.runs_dir.iterdir():
                if not child.is_dir() or child.name.startswith("_"):
                    continue
                resolved = str(child.resolve())
                if resolved in seen:
                    continue
                has_out = any(
                    (child / fname).is_file()
                    for fname in ("sig.000", "eig.000", "eig2.000", "error_estimates", "input.dat")
                )
                if not has_out:
                    continue
                seen[resolved] = {
                    "run_id": child.name,
                    "work_dir": str(child),
                    "status": "saved",
                    "exit_code": 0,
                    "task": None,
                    "genus": None,
                    "mtime": child.stat().st_mtime,
                }

        items = sorted(seen.values(), key=lambda x: x["mtime"], reverse=True)
        return items[:limit]
