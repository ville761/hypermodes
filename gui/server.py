#!/usr/bin/env python3
"""Local web GUI server for hypermodes."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import mimetypes
import os
import queue
import re
import signal
import subprocess
import sys
import threading
import urllib.parse
import uuid
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from hyperbolic import build_surface_model
from namelist import extract_leading_comments, format_namelist, parse_namelist, validate_topology
from parsers import (
    extract_weyl_info,
    list_evec_files,
    merge_eigenvalue_table,
    pack_psi_for_tiler,
    parse_domain_dat,
    parse_error_estimates,
    parse_hexagon_out,
    parse_psi_data,
    parse_psi_file,
    parse_sigma_file,
)
from runner import (
    JobManager,
    build_cli_command,
    build_process_env,
    build_spectral_det_command,
    format_cli_preview,
)


REPO_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = Path(__file__).resolve().parent / "static"
EXAMPLES_DIR = REPO_ROOT / "examples"
SCRIPTS_DIR = REPO_ROOT / "scripts"
SPECTRAL_DET_SCRIPT = SCRIPTS_DIR / "spectral_determinant.py"
RUNS_DIR = REPO_ROOT / ".gui_runs"

JOB_MANAGER = JobManager(RUNS_DIR)

# When True (--cloud or HYPERMODES_CLOUD_MODE=1), restrict directory browsing/loading
# to RUNS_DIR and EXAMPLES_DIR and clamp OMP_NUM_THREADS to local CPU count.
CLOUD_MODE: bool = os.environ.get("HYPERMODES_CLOUD_MODE", "").strip().lower() in ("1", "true", "yes")


def _allowed_cloud_roots() -> tuple[Path, ...]:
    return (RUNS_DIR.resolve(), EXAMPLES_DIR.resolve())


def is_path_allowed(target: Path) -> bool:
    """Return True if target is permitted under the current mode (always True locally)."""
    if not CLOUD_MODE:
        return True
    resolved = target.expanduser().resolve()
    return any(resolved.is_relative_to(root) for root in _allowed_cloud_roots())


def _cli_overrides_from_config(cfg: dict[str, Any]) -> tuple[dict[str, Any], int | None]:
    """Extract CLI-only overrides (like --rc) and OMP_NUM_THREADS from config."""
    overrides: dict[str, Any] = {}
    rc = cfg.get("rc")
    if rc is not None and str(rc).strip() != "":
        overrides["rc"] = float(rc)
    omp = cfg.get("omp_threads")
    omp_threads = int(omp) if omp is not None and str(omp).strip() != "" else None
    if CLOUD_MODE and omp_threads is not None:
        omp_threads = max(1, min(omp_threads, os.cpu_count() or 1))
    return overrides, omp_threads

_SPECTRAL_DET_MOD: Any = None


def _load_spectral_det_module() -> Any:
    global _SPECTRAL_DET_MOD
    if _SPECTRAL_DET_MOD is None and SPECTRAL_DET_SCRIPT.is_file():
        spec = importlib.util.spec_from_file_location("spectral_determinant", SPECTRAL_DET_SCRIPT)
        if spec and spec.loader:
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            _SPECTRAL_DET_MOD = mod
    return _SPECTRAL_DET_MOD


def list_reference_spectra() -> list[dict[str, Any]]:
    """List *_eigen.dat reference spectral files in examples/."""
    if not EXAMPLES_DIR.is_dir():
        return []
    genus_hints = {"bolza": 2, "klein": 3, "bring": 4}
    systole_hints = {"bolza": 3.05714184, "klein": 3.93594625, "bring": 4.79565503}
    items: list[dict[str, Any]] = []
    for p in sorted(EXAMPLES_DIR.glob("*_eigen.dat")):
        low = p.name.lower()
        genus = 2
        systole = None
        for key, g_val in genus_hints.items():
            if key in low:
                genus = g_val
                systole = systole_hints.get(key)
                break
        items.append({
            "name": p.name,
            "genus": genus,
            "systole": systole,
            "format": "pairs",
        })
    return items


def _parse_spectral_det_stdout(stdout_text: str) -> dict[str, Any]:
    """Extract structured summary metrics from spectral_determinant.py stdout."""
    out: dict[str, Any] = {}
    m_load = re.search(
        r"Loaded\s+(\d+)\s+distinct eigenvalues\s+\((\d+)\s+modes\).*lam in \[([0-9eE.+-]+),\s*([0-9eE.+-]+)\]",
        stdout_text,
    )
    if m_load:
        out["n_distinct"] = int(m_load.group(1))
        out["n_total"] = int(m_load.group(2))
        out["lam_min"] = float(m_load.group(3))
        out["lam_max"] = float(m_load.group(4))

    m_t0_star = re.search(r"t0\*\s*=\s*([0-9eE.+-]+)\s*\(\|d log det / dt0\|\s*=\s*([0-9eE.+-]+)\)", stdout_text)
    if m_t0_star:
        out["t0"] = float(m_t0_star.group(1))
        out["slope"] = float(m_t0_star.group(2))
    else:
        m_t0_exp = re.search(r"Evaluation at explicit t0\s*=\s*([0-9eE.+-]+)", stdout_text)
        if m_t0_exp:
            out["t0"] = float(m_t0_exp.group(1))
            out["slope"] = None

    m_ld = re.search(r"log det'\(Delta\)\s*=\s*([0-9eE.+-]+)", stdout_text)
    if m_ld:
        out["log_det"] = float(m_ld.group(1))

    m_det = re.search(r"^\s*det'\(Delta\)\s*=\s*([0-9eE.+-]+)", stdout_text, flags=re.MULTILINE)
    if m_det:
        out["det"] = float(m_det.group(1))

    m_tail = re.search(r"weyl_tail\s*=\s*([0-9eE.+-]+)\s*\(exp\(-lam_max\*t0\*?\)\s*=\s*([0-9eE.+-]+)\)", stdout_text)
    if m_tail:
        out["weyl_tail"] = float(m_tail.group(1))
        out["exp_lam_t0"] = float(m_tail.group(2))

    m_sys = re.search(r"systole scale\s*=\s*([0-9eE.+-]+)", stdout_text)
    if m_sys:
        out["systole_scale"] = float(m_sys.group(1))

    return out


def find_hypermodes_binary() -> Path | None:
    for name in ("hypermodes", "hypermodes.exe"):
        candidate = REPO_ROOT / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    return None


def compute_cli_preview(cfg: dict[str, Any], input_filename: str = "input.dat") -> str:
    """Return a formatted shell-safe preview string for the current configuration."""
    overrides, omp_threads = _cli_overrides_from_config(cfg)
    _, env_overrides = build_process_env(omp_threads=omp_threads)
    cmd = build_cli_command(Path("./hypermodes"), Path(input_filename), overrides=overrides)
    return format_cli_preview(cmd, env_overrides=env_overrides)


def collect_results(
    work_dir: Path,
    stdout_text: str = "",
    config: dict[str, Any] | None = None,
    warnings: list[str] | None = None,
) -> dict[str, Any]:
    """Collect and parse all hypermodes output files in a directory, honoring ouf..ouf4."""
    cfg = config or {}
    ouf = str(cfg.get("ouf") or "sig").strip() or "sig"
    ouf2 = str(cfg.get("ouf2") or "eig").strip() or "eig"
    ouf3 = str(cfg.get("ouf3") or "eig2").strip() or "eig2"
    ouf4 = str(cfg.get("ouf4") or "error_estimates").strip() or "error_estimates"

    hexagons = parse_hexagon_out(work_dir / "hexagon.out")
    domain = parse_domain_dat(work_dir / "domain.dat")
    sig_data = parse_sigma_file(work_dir / f"{ouf}.000")
    eig_path = work_dir / f"{ouf2}.000"
    if not eig_path.is_file() and (work_dir / ouf2).is_file():
        eig_path = work_dir / ouf2
    eig_data = parse_sigma_file(eig_path)
    eig2_data = parse_sigma_file(work_dir / f"{ouf3}.000")
    err_data = parse_error_estimates(work_dir / ouf4)
    eigenvalues = merge_eigenvalue_table(eig_data, eig2_data, err_data)
    psi_list = parse_psi_data(work_dir / "psi-data")
    evec_files = list_evec_files(work_dir)
    weyl_check = extract_weyl_info(stdout_text)

    res: dict[str, Any] = {
        "work_dir": str(work_dir),
        "hexagons": hexagons,
        "domain": domain,
        "sig": sig_data,
        "eig": eig_data,
        "eig2": eig2_data,
        "error_estimates": err_data,
        "eigenvalues": eigenvalues,
        "psi_list": psi_list,
        "evec_files": evec_files,
        "weyl_check": weyl_check,
        "warnings": list(warnings or []),
    }
    if cfg:
        try:
            validation = validate_topology(cfg)
            if validation["valid"]:
                res["surface_model"] = build_surface_model(cfg)
        except Exception:
            pass
    return res


def list_examples() -> list[dict[str, Any]]:
    if not EXAMPLES_DIR.is_dir():
        return []
    files = sorted(
        p for p in EXAMPLES_DIR.iterdir()
        if p.is_file() and (p.name.endswith("_input.dat") or p.name == "input.dat")
    )
    items: list[dict[str, Any]] = []
    for p in files:
        text = p.read_text(encoding="utf-8", errors="replace")
        cfg = parse_namelist(text)
        comments = extract_leading_comments(text)
        first_line = comments.splitlines()[0] if comments else p.name
        items.append({
            "name": p.name,
            "genus": cfg.get("genus", 2),
            "chart_mode": cfg.get("chart_mode", 0),
            "description": first_line,
        })
    return items


def browse_directories(raw_path: str) -> dict[str, Any]:
    """Safely list subdirectories and hypermodes output indicators for the directory picker."""
    if CLOUD_MODE:
        RUNS_DIR.mkdir(parents=True, exist_ok=True)
        roots = _allowed_cloud_roots()
        if not raw_path.strip():
            # Virtual root listing only allowed cloud folders
            return {
                "current": str(RUNS_DIR.resolve()),
                "parent": None,
                "has_outputs": False,
                "subdirs": [
                    {
                        "name": r.name,
                        "path": str(r),
                        "has_outputs": any(
                            (r / f).is_file()
                            for f in ("sig.000", "eig.000", "eig2.000", "error_estimates", "domain.dat", "input.dat")
                        ),
                    }
                    for r in roots
                    if r.is_dir()
                ],
            }
        cand = Path(raw_path).expanduser().resolve()
        if not is_path_allowed(cand) or not cand.is_dir():
            cand = RUNS_DIR.resolve()
        target = cand
        parent_cand = target.parent if target.parent != target else None
        parent = parent_cand if (parent_cand is not None and is_path_allowed(parent_cand)) else None
    else:
        target = Path(raw_path).expanduser().resolve() if raw_path.strip() else REPO_ROOT
        if not target.is_dir():
            target = REPO_ROOT
        parent = target.parent if target.parent != target else None
    subdirs: list[dict[str, Any]] = []
    try:
        for child in sorted(target.iterdir(), key=lambda p: p.name.lower()):
            if not child.is_dir():
                continue
            if child.name.startswith(".") and child.name != ".gui_runs":
                continue
            has_outputs = any(
                (child / f).is_file()
                for f in ("sig.000", "eig.000", "eig2.000", "error_estimates", "domain.dat", "input.dat")
            )
            subdirs.append({
                "name": child.name,
                "path": str(child),
                "has_outputs": has_outputs,
            })
    except PermissionError:
        pass

    current_has_outputs = any(
        (target / f).is_file()
        for f in ("sig.000", "eig.000", "eig2.000", "error_estimates", "domain.dat", "input.dat")
    )
    return {
        "current": str(target),
        "parent": str(parent) if parent else None,
        "has_outputs": current_has_outputs,
        "subdirs": subdirs[:120],
    }


def _safe_surface_model(cfg: dict[str, Any]) -> dict[str, Any] | None:
    try:
        v = validate_topology(cfg)
        if v["valid"]:
            return build_surface_model(cfg)
    except Exception:
        return None
    return None


class HypermodesHandler(BaseHTTPRequestHandler):
    server_version = "HypermodesGUI/2.0"

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
        pass

    def _send_json(self, payload: Any, status: int = HTTPStatus.OK) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _read_json_body(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length) if length > 0 else b"{}"
        return json.loads(raw.decode("utf-8"))

    def _handle_sse_stream(self, run_id: str, since: int) -> None:
        job = JOB_MANAGER.get(run_id)
        if not job:
            self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
            return

        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", "text/event-stream; charset=utf-8")
        self.send_header("Cache-Control", "no-cache")
        self.send_header("Connection", "keep-alive")
        self.end_headers()

        def _write_event(event_type: str, data: dict[str, Any]) -> bool:
            try:
                chunk = f"event: {event_type}\ndata: {json.dumps(data)}\n\n".encode("utf-8")
                self.wfile.write(chunk)
                self.wfile.flush()
                return True
            except (BrokenPipeError, ConnectionResetError, OSError):
                return False

        backlog, sub_q, already_done = job.subscribe(since=since)
        try:
            for evt in backlog:
                if not _write_event("log", evt):
                    return
            if already_done:
                snap = job.snapshot(since=len(job.events))
                _write_event("done", {
                    "status": snap["status"],
                    "exit_code": snap["exit_code"],
                    "elapsed": snap["elapsed"],
                    "total_events": snap["total_logs"],
                    "warnings": snap["warnings"],
                })
                return

            while True:
                try:
                    item = sub_q.get(timeout=15.0)
                except queue.Empty:
                    # Keepalive heartbeat
                    try:
                        self.wfile.write(b": keepalive\n\n")
                        self.wfile.flush()
                    except (BrokenPipeError, ConnectionResetError, OSError):
                        return
                    continue
                if item is None:
                    return
                if item.get("type") == "done":
                    _write_event("done", item)
                    return
                if not _write_event("log", item):
                    return
        finally:
            job.unsubscribe(sub_q)

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        qs = urllib.parse.parse_qs(parsed.query)

        if path == "/healthz":
            binary = find_hypermodes_binary()
            self._send_json({
                "ok": binary is not None,
                "binary_found": binary is not None,
                "cloud_mode": CLOUD_MODE,
            })
            return

        if path == "/api/status":
            binary = find_hypermodes_binary()
            self._send_json({
                "binary_found": binary is not None,
                "binary_path": str(binary) if binary else None,
                "repo_root": str(RUNS_DIR.resolve() if CLOUD_MODE else REPO_ROOT),
                "cloud_mode": CLOUD_MODE,
                "cpu_count": os.cpu_count() or 1,
                "examples": list_examples(),
                "reference_spectra": list_reference_spectra(),
                "spectral_det_available": SPECTRAL_DET_SCRIPT.is_file(),
                "recent_runs": JOB_MANAGER.list_runs(limit=15),
            })
            return

        if path == "/api/examples":
            self._send_json({"examples": list_examples()})
            return

        if path == "/api/runs":
            self._send_json({"runs": JOB_MANAGER.list_runs(limit=30)})
            return

        if path == "/api/browse-dirs":
            raw_p = qs.get("path", [""])[0]
            self._send_json(browse_directories(raw_p))
            return

        if path == "/api/example":
            name = qs.get("name", [""])[0]
            target = (EXAMPLES_DIR / name).resolve()
            if not name or target.parent != EXAMPLES_DIR.resolve() or not target.is_file():
                self._send_json({"error": "Example not found."}, status=HTTPStatus.NOT_FOUND)
                return
            raw_text = target.read_text(encoding="utf-8", errors="replace")
            cfg = parse_namelist(raw_text)
            validation = validate_topology(cfg)
            self._send_json({
                "name": name,
                "raw_text": raw_text,
                "config": cfg,
                "validation": validation,
                "cli_preview": compute_cli_preview(cfg),
                "surface_model": _safe_surface_model(cfg),
            })
            return

        if path.startswith("/api/run/") and path.endswith("/stream"):
            run_id = path.split("/")[3]
            since = int(qs.get("since", ["0"])[0])
            self._handle_sse_stream(run_id, since=since)
            return

        if path.startswith("/api/run/") and path.endswith("/results"):
            run_id = path.split("/")[3]
            job = JOB_MANAGER.get(run_id)
            if not job:
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            res = collect_results(
                job.work_dir,
                stdout_text=job.stdout_text(),
                config=job.config,
                warnings=job.warnings,
            )
            res["run_id"] = run_id
            res["exit_code"] = job.exit_code
            res["status"] = job.status
            self._send_json(res)
            return

        if path.startswith("/api/run/"):
            run_id = path.split("/")[3]
            since = int(qs.get("since", ["0"])[0])
            job = JOB_MANAGER.get(run_id)
            if not job:
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            self._send_json(job.snapshot(since=since))
            return

        if path == "/api/psi":
            run_id = qs.get("run_id", [""])[0]
            filename = qs.get("file", ["psi.0001"])[0]
            dir_param = qs.get("dir", [""])[0]
            cfg_for_model: dict[str, Any] | None = None

            if run_id:
                job = JOB_MANAGER.get(run_id)
                if not job:
                    self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                    return
                base_dir = job.work_dir
                cfg_for_model = job.config
            elif dir_param:
                base_dir = Path(dir_param).expanduser().resolve()
                if not is_path_allowed(base_dir):
                    self._send_json({"error": "Directory access denied in cloud mode."}, status=HTTPStatus.FORBIDDEN)
                    return
                inp = base_dir / "input.dat"
                if inp.is_file():
                    cfg_for_model = parse_namelist(inp.read_text(encoding="utf-8", errors="replace"))
            else:
                self._send_json({"error": "Missing run_id or dir."}, status=HTTPStatus.BAD_REQUEST)
                return

            target = (base_dir / filename).resolve()
            if target.parent != base_dir.resolve() or not target.is_file():
                self._send_json({"error": f"File {filename} not found."}, status=HTTPStatus.NOT_FOUND)
                return

            psi_raw = parse_psi_file(target)
            model = _safe_surface_model(cfg_for_model) if cfg_for_model else None
            if model:
                payload = pack_psi_for_tiler(psi_raw, model)
            else:
                payload = psi_raw
            self._send_json(payload)
            return

        # Static file serving (safe is_relative_to check)
        rel = "index.html" if path == "/" else path.lstrip("/")
        static_root = STATIC_DIR.resolve()
        static_file = (static_root / rel).resolve()
        if not static_file.is_relative_to(static_root) or not static_file.is_file():
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")
            return
        mime, _ = mimetypes.guess_type(str(static_file))
        data = static_file.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", mime or "application/octet-stream")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()
        self.wfile.write(data)

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path

        try:
            body = self._read_json_body()
        except Exception as exc:
            self._send_json({"error": f"Invalid JSON body: {exc}"}, status=HTTPStatus.BAD_REQUEST)
            return

        if path == "/api/parse-namelist":
            raw_text = body.get("raw_text", "")
            try:
                cfg = parse_namelist(raw_text)
                validation = validate_topology(cfg)
                self._send_json({
                    "config": cfg,
                    "validation": validation,
                    "cli_preview": compute_cli_preview(cfg),
                    "surface_model": _safe_surface_model(cfg),
                })
            except Exception as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
            return

        if path == "/api/format-namelist":
            cfg = body.get("config", {})
            try:
                validation = validate_topology(cfg)
                raw_text = format_namelist(cfg)
                cli_preview = compute_cli_preview(cfg)
                self._send_json({
                    "raw_text": raw_text,
                    "validation": validation,
                    "cli_preview": cli_preview,
                    "surface_model": _safe_surface_model(cfg),
                })
            except Exception as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
            return

        if path == "/api/preview-geometry":
            cfg = dict(body.get("config", {}))
            validation = validate_topology(cfg)
            if not validation["valid"]:
                self._send_json({"error": "Invalid topology", "validation": validation}, status=HTTPStatus.BAD_REQUEST)
                return

            # Fast exact hyperbolic geometry model computed directly in Python (zero race, < 2ms)
            try:
                model = build_surface_model(cfg)
            except Exception as exc:
                self._send_json({"error": f"Failed to build surface geometry: {exc}"}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return

            # Optionally verify with Fortran binary if requested (isolated async job)
            hexagons: list[Any] = []
            domain: dict[str, Any] = {"mode": model["mode"], "polygons": [p["vertices"] for p in model["connected_domain"]]}
            if body.get("verify_with_binary"):
                binary = find_hypermodes_binary()
                if binary:
                    geom_cfg = dict(cfg)
                    geom_cfg.update({
                        "task": 1,
                        "N": 8,
                        "nb1": 10,
                        "nr": 4,
                        "lam0": 0.5,
                        "lam1": 0.5,
                        "dlam1": 1.0,
                        "bisec": False,
                        "target_err": None,
                    })
                    preview_dir = RUNS_DIR / f"_preview_{uuid.uuid4().hex[:8]}"
                    job = JOB_MANAGER.launch(
                        binary=binary,
                        work_dir=preview_dir,
                        input_filename="input.dat",
                        input_text=format_namelist(geom_cfg),
                        config=geom_cfg,
                        kind="preview",
                    )
                    if job.wait(timeout=30.0) and job.exit_code == 0:
                        hexagons = parse_hexagon_out(preview_dir / "hexagon.out")
                        domain = parse_domain_dat(preview_dir / "domain.dat")

            self._send_json({
                "surface_model": model,
                "hexagons": hexagons,
                "domain": domain,
            })
            return

        if path == "/api/run":
            binary = find_hypermodes_binary()
            if not binary:
                self._send_json(
                    {"error": "hypermodes binary not found. Run 'make' in the repository root first."},
                    status=HTTPStatus.BAD_REQUEST,
                )
                return

            raw_override = body.get("raw_text")
            use_raw = isinstance(raw_override, str) and raw_override.strip() != ""
            try:
                cfg = parse_namelist(raw_override) if use_raw else dict(body.get("config", {}))
                # Preserve CLI-only extras from config when running raw text
                if use_raw and isinstance(body.get("config"), dict):
                    for extra_k in ("rc", "omp_threads"):
                        if extra_k in body["config"]:
                            cfg[extra_k] = body["config"][extra_k]
                validation = validate_topology(cfg)
            except Exception as exc:
                self._send_json({"error": f"Invalid configuration: {exc}"}, status=HTTPStatus.BAD_REQUEST)
                return

            if not validation["valid"]:
                self._send_json(
                    {"error": "; ".join(validation["errors"]), "validation": validation},
                    status=HTTPStatus.BAD_REQUEST,
                )
                return

            task_num = int(cfg.get("task", 6))
            base_work_dir = body.get("work_dir")
            base_run_id = body.get("base_run_id")

            # Tasks 2, 3, 4, 5 require existing eigenvalue files (eig / eig2.000 / eig.000).
            # Reuse the active/selected work_dir when available!
            work_dir: Path | None = None
            if task_num in (2, 3, 4, 5):
                if base_run_id:
                    prev_job = JOB_MANAGER.get(str(base_run_id))
                    if prev_job and prev_job.work_dir.is_dir():
                        work_dir = prev_job.work_dir
                if work_dir is None and base_work_dir:
                    cand = Path(str(base_work_dir)).expanduser().resolve()
                    if cand.is_dir() and is_path_allowed(cand):
                        work_dir = cand

            run_id = uuid.uuid4().hex[:10]
            if work_dir is None:
                work_dir = RUNS_DIR / run_id

            input_text = raw_override if use_raw else format_namelist(cfg)
            try:
                overrides, omp_threads = _cli_overrides_from_config(cfg)
                job = JOB_MANAGER.launch(
                    binary=binary,
                    work_dir=work_dir,
                    input_filename="input.dat",
                    input_text=input_text,
                    config=cfg,
                    cli_overrides=overrides,
                    omp_threads=omp_threads,
                    kind="solve",
                    run_id=run_id,
                )
            except ValueError as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return

            self._send_json({
                "run_id": job.run_id,
                "work_dir": str(job.work_dir),
                "cli_preview": job.cli_preview,
            })
            return

        if path.startswith("/api/run/") and path.endswith("/cancel"):
            run_id = path.split("/")[3]
            if not JOB_MANAGER.cancel(run_id):
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            self._send_json({"ok": True})
            return

        if path == "/api/plot-eigenfunction":
            binary = find_hypermodes_binary()
            if not binary:
                self._send_json(
                    {"error": "hypermodes binary not found. Run 'make' in the repository root first."},
                    status=HTTPStatus.BAD_REQUEST,
                )
                return

            try:
                cfg = dict(body.get("config", {}))
                lam = float(body.get("lambda", 0.0))
                dl = float(body.get("dl", cfg.get("dl") or 0.08))
                if dl <= 0.0:
                    raise ValueError("dl must be > 0.")
                validation = validate_topology(cfg)
                if not validation["valid"]:
                    self._send_json(
                        {"error": "; ".join(validation["errors"]), "validation": validation},
                        status=HTTPStatus.BAD_REQUEST,
                    )
                    return
                surface_model = build_surface_model(cfg)
            except Exception as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return

            # Cancel any superseded in-flight plot job and use an isolated unique temp directory
            JOB_MANAGER.cancel_kind("plot")
            plot_id = f"plot_{uuid.uuid4().hex[:8]}"
            plot_dir = RUNS_DIR / "_plots" / plot_id
            plot_dir.mkdir(parents=True, exist_ok=True)

            eig_file = plot_dir / "eig_single"
            eig_file.write_text(f"{lam:.16g}\n", encoding="utf-8")

            plot_cfg = dict(cfg)
            plot_cfg.update({
                "task": 5,
                "dl": dl,
                "ouf2": "eig_single",
            })
            overrides, omp_threads = _cli_overrides_from_config(plot_cfg)
            job = JOB_MANAGER.launch(
                binary=binary,
                work_dir=plot_dir,
                input_filename="input.dat",
                input_text=format_namelist(plot_cfg, task_override=5),
                config=plot_cfg,
                cli_overrides=overrides,
                omp_threads=omp_threads,
                kind="plot",
                run_id=plot_id,
            )

            finished = job.wait(timeout=180.0)
            if not finished:
                JOB_MANAGER.cancel(plot_id)
                self._send_json({"error": "Eigenfunction plot timed out after 180s."}, status=HTTPStatus.GATEWAY_TIMEOUT)
                return
            if job.status == "cancelled":
                self._send_json({"error": "Plot request was cancelled."}, status=HTTPStatus.CONFLICT)
                return
            if job.exit_code != 0:
                err_msg = job.stderr_text() or job.stdout_text() or f"task=5 failed (exit {job.exit_code})."
                self._send_json({"error": err_msg}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return

            psi_path = plot_dir / "psi.0001"
            if not psi_path.is_file():
                self._send_json({"error": "psi.0001 was not generated."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return

            psi_raw = parse_psi_file(psi_path)
            payload = pack_psi_for_tiler(psi_raw, surface_model)
            payload["lambda"] = lam
            payload["dl"] = dl
            payload["hexagons"] = parse_hexagon_out(plot_dir / "hexagon.out")
            payload["domain"] = parse_domain_dat(plot_dir / "domain.dat")
            payload["log"] = job.stdout_text()
            payload["warnings"] = list(job.warnings)
            payload["cli_preview"] = job.cli_preview
            self._send_json(payload)
            return

        if path == "/api/spectral-determinant":
            if not SPECTRAL_DET_SCRIPT.is_file():
                self._send_json(
                    {"error": "scripts/spectral_determinant.py not found."},
                    status=HTTPStatus.NOT_FOUND,
                )
                return

            try:
                genus = int(body.get("genus", 2))
                source = str(body.get("source", "run")).strip()
                sig_tol = float(body.get("sig_tol", 1.0e-3))
                gap_min = float(body.get("gap_min", 20.0))
                t0_raw = body.get("t0")
                t0_val = float(t0_raw) if t0_raw is not None and str(t0_raw).strip() != "" else None
                t0_min = float(body.get("t0_min", 0.05))
                t0_max = float(body.get("t0_max", 0.45))
                tail_correct = bool(body.get("tail_correct", True))
                sys_raw = body.get("systole")
                systole = float(sys_raw) if sys_raw is not None and str(sys_raw).strip() != "" else None
            except (TypeError, ValueError) as exc:
                self._send_json({"error": f"Invalid parameter: {exc}"}, status=HTTPStatus.BAD_REQUEST)
                return

            eig_path: Path | None = None
            display_eig: str = ""
            fmt = "eig"
            temp_dir: Path | None = None

            if source.startswith("reference:"):
                ref_name = source.split(":", 1)[1].strip()
                cand = (EXAMPLES_DIR / ref_name).resolve()
                if not ref_name or cand.parent != EXAMPLES_DIR.resolve() or not cand.is_file():
                    self._send_json({"error": f"Reference spectrum not found: {ref_name}"}, status=HTTPStatus.NOT_FOUND)
                    return
                eig_path = cand
                display_eig = f"examples/{ref_name}"
                fmt = "pairs"
            elif source == "table":
                rows = body.get("eigenvalues") or []
                pairs_lines = []
                for r in rows:
                    try:
                        lam_v = float(r.get("lambda", 0.0))
                        mult_v = int(r.get("mult") or 1)
                        if lam_v > 0.0 and mult_v > 0:
                            pairs_lines.append(f"{lam_v:.15g} {mult_v}")
                    except (TypeError, ValueError):
                        continue
                if not pairs_lines:
                    self._send_json(
                        {"error": "No positive eigenvalues in current table. Run the solver or pick a reference spectrum."},
                        status=HTTPStatus.BAD_REQUEST,
                    )
                    return
                temp_dir = RUNS_DIR / "_spectral_det" / uuid.uuid4().hex[:8]
                temp_dir.mkdir(parents=True, exist_ok=True)
                eig_path = temp_dir / "eigenvalues_pairs.dat"
                eig_path.write_text("# lambda multiplicity\n" + "\n".join(pairs_lines) + "\n", encoding="utf-8")
                display_eig = "eigenvalues_pairs.dat"
                fmt = "pairs"
            else:
                # Active run or loaded directory
                run_id = body.get("run_id")
                work_dir_str = body.get("work_dir")
                base_dir: Path | None = None
                cfg_run: dict[str, Any] = {}
                if run_id:
                    job = JOB_MANAGER.get(str(run_id))
                    if job and job.work_dir.is_dir():
                        base_dir = job.work_dir
                        cfg_run = job.config
                if base_dir is None and work_dir_str:
                    cand_dir = Path(str(work_dir_str)).expanduser().resolve()
                    if not is_path_allowed(cand_dir):
                        self._send_json({"error": "Directory access denied in cloud mode."}, status=HTTPStatus.FORBIDDEN)
                        return
                    if cand_dir.is_dir():
                        base_dir = cand_dir
                if base_dir is None:
                    self._send_json(
                        {"error": "No active run or directory loaded. Run the solver, load a directory, or choose a reference spectrum."},
                        status=HTTPStatus.BAD_REQUEST,
                    )
                    return
                ouf2 = str(cfg_run.get("ouf2") or "eig").strip() or "eig"
                ouf3 = str(cfg_run.get("ouf3") or "eig2").strip() or "eig2"
                for fname in (f"{ouf3}.000", f"{ouf2}.000", ouf2, "eig2.000", "eig.000"):
                    cand = base_dir / fname
                    if cand.is_file() and cand.stat().st_size > 0:
                        # Check it has at least one non-comment data line
                        has_data = any(
                            ln.strip() and not ln.lstrip().startswith("#")
                            for ln in cand.read_text(encoding="utf-8", errors="replace").splitlines()
                        )
                        if has_data:
                            eig_path = cand
                            display_eig = fname
                            fmt = "eig"
                            break
                if eig_path is None:
                    self._send_json(
                        {"error": f"No non-empty eig2.000 / eig.000 file found in {base_dir}."},
                        status=HTTPStatus.NOT_FOUND,
                    )
                    return

            try:
                cmd = build_spectral_det_command(
                    python_exe=sys.executable,
                    script_path=SPECTRAL_DET_SCRIPT,
                    eig_file=eig_path,
                    genus=genus,
                    fmt=fmt,
                    sig_tol=sig_tol,
                    gap_min=gap_min,
                    t0=t0_val,
                    t0_min=t0_min,
                    t0_max=t0_max,
                    sweep=True,
                    tail_correct=tail_correct,
                    systole=systole,
                )
                display_cmd = build_spectral_det_command(
                    python_exe="python3",
                    script_path="scripts/spectral_determinant.py",
                    eig_file=display_eig,
                    genus=genus,
                    fmt=fmt,
                    sig_tol=sig_tol,
                    gap_min=gap_min,
                    t0=t0_val,
                    t0_min=t0_min,
                    t0_max=t0_max,
                    sweep=True,
                    tail_correct=tail_correct,
                    systole=systole,
                )
                cli_preview = format_cli_preview(display_cmd)
            except ValueError as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return

            proc = subprocess.run(
                cmd,
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                timeout=30,
            )
            if proc.returncode != 0:
                self._send_json(
                    {
                        "error": proc.stderr.strip() or proc.stdout.strip() or f"spectral_determinant.py exited with {proc.returncode}",
                        "stdout": proc.stdout,
                        "stderr": proc.stderr,
                        "cli_preview": cli_preview,
                    },
                    status=HTTPStatus.BAD_REQUEST,
                )
                return

            summary = _parse_spectral_det_stdout(proc.stdout)

            # Build smooth plateau curve using spectral_determinant.py functions directly
            curve: list[dict[str, Any]] = []
            sd_mod = _load_spectral_det_module()
            if sd_mod is not None:
                try:
                    if fmt == "eig":
                        eigs_mults, _ = sd_mod.load_hypermodes_eig(eig_path, sig_tol=sig_tol, gap_min=gap_min)
                    else:
                        eigs_mults = sd_mod.load_pairs_file(eig_path)
                    if eigs_mults:
                        eigs_mults.sort(key=lambda pair: pair[0])
                        lam_max_val = eigs_mults[-1][0]
                        n_pts = 61
                        for idx_p in range(n_pts):
                            t_cur = t0_min + (t0_max - t0_min) * idx_p / (n_pts - 1)
                            ld_raw = sd_mod.log_det_prime(eigs_mults, genus, t_cur)
                            w_tail = sd_mod.weyl_tail(lam_max_val, genus, t_cur)
                            ld_corr = ld_raw - w_tail
                            pt: dict[str, Any] = {
                                "t0": t_cur,
                                "log_det_raw": ld_raw,
                                "det_raw": math.exp(ld_raw) if ld_raw < 700 else None,
                                "log_det_corr": ld_corr,
                                "det_corr": math.exp(ld_corr) if ld_corr < 700 else None,
                                "weyl_tail": w_tail,
                                "exp_lam_t0": math.exp(-lam_max_val * t_cur) if lam_max_val * t_cur < 700 else 0.0,
                            }
                            if systole is not None:
                                arg_s = -(systole ** 2) / (4.0 * t_cur)
                                pt["systole_scale"] = math.exp(arg_s) if arg_s > -700 else 0.0
                            curve.append(pt)
                except Exception:
                    pass

            warnings = [ln.strip() for ln in proc.stderr.splitlines() if ln.strip()]
            self._send_json({
                "ok": True,
                "source": display_eig,
                "format": fmt,
                "genus": genus,
                "tail_correct": tail_correct,
                "cli_preview": cli_preview,
                "summary": summary,
                "curve": curve,
                "stdout": proc.stdout,
                "stderr": proc.stderr,
                "warnings": warnings,
            })
            return

        if path == "/api/load-directory":
            dir_str = str(body.get("dir", "")).strip()
            if not dir_str:
                self._send_json({"error": "Directory path is required."}, status=HTTPStatus.BAD_REQUEST)
                return
            target_dir = Path(dir_str).expanduser().resolve()
            if not is_path_allowed(target_dir):
                self._send_json(
                    {"error": "Directory access is restricted to .gui_runs/ and examples/ in cloud mode."},
                    status=HTTPStatus.FORBIDDEN,
                )
                return
            if not target_dir.is_dir():
                self._send_json({"error": f"Directory not found: {target_dir}"}, status=HTTPStatus.NOT_FOUND)
                return

            cfg: dict[str, Any] | None = None
            raw_text = ""
            input_file = target_dir / "input.dat"
            if input_file.is_file():
                raw_text = input_file.read_text(encoding="utf-8", errors="replace")
                cfg = parse_namelist(raw_text)

            res = collect_results(target_dir, config=cfg)
            if cfg is not None:
                res["config"] = cfg
                res["raw_text"] = raw_text
                res["validation"] = validate_topology(cfg)
                res["cli_preview"] = compute_cli_preview(cfg)
            self._send_json(res)
            return

        self._send_json({"error": "Unknown endpoint."}, status=HTTPStatus.NOT_FOUND)


def main() -> None:
    global CLOUD_MODE
    default_port = int(os.environ.get("PORT", "8765"))
    parser = argparse.ArgumentParser(description="Run the Hypermodes local/cloud web GUI.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=default_port, help="Bind port (default: $PORT or 8765)")
    parser.add_argument("--no-browser", action="store_true", help="Do not automatically open a browser tab")
    parser.add_argument(
        "--cloud",
        action="store_true",
        help="Enable cloud-mode hardening (restricts directory browsing to .gui_runs/ and examples/ and caps threads)",
    )
    args = parser.parse_args()

    if args.cloud:
        CLOUD_MODE = True

    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    server = ThreadingHTTPServer((args.host, args.port), HypermodesHandler)
    url = f"http://{args.host}:{args.port}"
    mode_tag = " [cloud mode]" if CLOUD_MODE else ""
    print(f"Hypermodes GUI{mode_tag} running at {url}", flush=True)
    print("Press Ctrl+C to stop.", flush=True)

    def _handle_sigterm(_signum: int, _frame: Any) -> None:
        threading.Thread(target=server.shutdown, daemon=True).start()

    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _handle_sigterm)

    if not args.no_browser and not CLOUD_MODE:
        threading.Timer(0.4, lambda: webbrowser.open(url)).start()

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down Hypermodes GUI...", flush=True)
    finally:
        JOB_MANAGER.shutdown()
        server.server_close()


if __name__ == "__main__":
    main()
