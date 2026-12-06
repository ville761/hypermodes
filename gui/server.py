#!/usr/bin/env python3
"""Local web GUI server for hypermodes."""

from __future__ import annotations

import argparse
import json
import mimetypes
import os
import subprocess
import threading
import time
import urllib.parse
import uuid
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from namelist import extract_leading_comments, format_namelist, parse_namelist, validate_topology
from parsers import (
    extract_weyl_info,
    merge_eigenvalue_table,
    parse_domain_dat,
    parse_error_estimates,
    parse_hexagon_out,
    parse_psi_data,
    parse_psi_file,
    parse_sigma_file,
)


REPO_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = Path(__file__).resolve().parent / "static"
EXAMPLES_DIR = REPO_ROOT / "examples"
RUNS_DIR = REPO_ROOT / ".gui_runs"


def find_hypermodes_binary() -> Path | None:
    for name in ("hypermodes", "hypermodes.exe"):
        candidate = REPO_ROOT / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    return None


class RunJob:
    def __init__(self, run_id: str, work_dir: Path, config: dict[str, Any]) -> None:
        self.run_id = run_id
        self.work_dir = work_dir
        self.config = config
        self.status = "starting"
        self.exit_code: int | None = None
        self.logs: list[str] = []
        self.started_at = time.time()
        self.finished_at: float | None = None
        self.process: subprocess.Popen[str] | None = None
        self.lock = threading.Lock()

    def append_log(self, line: str) -> None:
        with self.lock:
            self.logs.append(line.rstrip("\n"))

    def snapshot(self, since: int = 0) -> dict[str, Any]:
        with self.lock:
            return {
                "run_id": self.run_id,
                "work_dir": str(self.work_dir),
                "status": self.status,
                "exit_code": self.exit_code,
                "logs": self.logs[since:],
                "total_logs": len(self.logs),
                "elapsed": (self.finished_at or time.time()) - self.started_at,
            }


JOBS: dict[str, RunJob] = {}
JOBS_LOCK = threading.Lock()


def collect_results(work_dir: Path, stdout_text: str = "") -> dict[str, Any]:
    """Collect and parse all hypermodes output files in a directory."""
    hexagons = parse_hexagon_out(work_dir / "hexagon.out")
    domain = parse_domain_dat(work_dir / "domain.dat")
    sig_data = parse_sigma_file(work_dir / "sig.000")
    eig_data = parse_sigma_file(work_dir / "eig.000")
    eig2_data = parse_sigma_file(work_dir / "eig2.000")
    err_data = parse_error_estimates(work_dir / "error_estimates")
    eigenvalues = merge_eigenvalue_table(eig_data, eig2_data, err_data)
    psi_list = parse_psi_data(work_dir / "psi-data")
    weyl_check = extract_weyl_info(stdout_text)

    return {
        "work_dir": str(work_dir),
        "hexagons": hexagons,
        "domain": domain,
        "sig": sig_data,
        "eig": eig_data,
        "eig2": eig2_data,
        "error_estimates": err_data,
        "eigenvalues": eigenvalues,
        "psi_list": psi_list,
        "weyl_check": weyl_check,
    }


def _launch_job(job: RunJob, binary: Path, input_text: str) -> None:
    job.work_dir.mkdir(parents=True, exist_ok=True)
    input_path = job.work_dir / "input.dat"
    input_path.write_text(input_text, encoding="utf-8")

    def worker() -> None:
        try:
            proc = subprocess.Popen(
                [str(binary), str(input_path)],
                cwd=str(job.work_dir),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            with job.lock:
                job.process = proc
                job.status = "running"

            if proc.stdout is not None:
                for line in proc.stdout:
                    job.append_log(line)

            rc = proc.wait()
            with job.lock:
                job.exit_code = rc
                if job.status != "cancelled":
                    job.status = "completed" if rc == 0 else "failed"
                job.finished_at = time.time()
        except Exception as exc:  # pragma: no cover - defensive
            job.append_log(f"Server error launching hypermodes: {exc}")
            with job.lock:
                job.exit_code = -1
                job.status = "failed"
                job.finished_at = time.time()

    t = threading.Thread(target=worker, daemon=True)
    t.start()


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


class HypermodesHandler(BaseHTTPRequestHandler):
    server_version = "HypermodesGUI/1.0"

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
        # Suppress noisy per-request logs in terminal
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

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        qs = urllib.parse.parse_qs(parsed.query)

        if path == "/api/status":
            binary = find_hypermodes_binary()
            self._send_json({
                "binary_found": binary is not None,
                "binary_path": str(binary) if binary else None,
                "repo_root": str(REPO_ROOT),
                "examples": list_examples(),
            })
            return

        if path == "/api/examples":
            self._send_json({"examples": list_examples()})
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
            })
            return

        if path.startswith("/api/run/") and path.endswith("/results"):
            run_id = path.split("/")[3]
            with JOBS_LOCK:
                job = JOBS.get(run_id)
            if not job:
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            stdout_text = "\n".join(job.logs)
            res = collect_results(job.work_dir, stdout_text)
            res["run_id"] = run_id
            self._send_json(res)
            return

        if path.startswith("/api/run/"):
            run_id = path.split("/")[3]
            since = int(qs.get("since", ["0"])[0])
            with JOBS_LOCK:
                job = JOBS.get(run_id)
            if not job:
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            self._send_json(job.snapshot(since=since))
            return

        if path == "/api/psi":
            run_id = qs.get("run_id", [""])[0]
            filename = qs.get("file", ["psi.0001"])[0]
            dir_param = qs.get("dir", [""])[0]

            if run_id:
                with JOBS_LOCK:
                    job = JOBS.get(run_id)
                if not job:
                    self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                    return
                base_dir = job.work_dir
            elif dir_param:
                base_dir = Path(dir_param).expanduser().resolve()
            else:
                self._send_json({"error": "Missing run_id or dir."}, status=HTTPStatus.BAD_REQUEST)
                return

            target = (base_dir / filename).resolve()
            if target.parent != base_dir.resolve() or not target.is_file():
                self._send_json({"error": f"File {filename} not found."}, status=HTTPStatus.NOT_FOUND)
                return
            self._send_json(parse_psi_file(target))
            return

        # Static file serving
        rel = "index.html" if path == "/" else path.lstrip("/")
        static_file = (STATIC_DIR / rel).resolve()
        if not str(static_file).startswith(str(STATIC_DIR.resolve())) or not static_file.is_file():
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")
            return
        mime, _ = mimetypes.guess_type(str(static_file))
        data = static_file.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", mime or "application/octet-stream")
        self.send_header("Content-Length", str(len(data)))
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
                self._send_json({"config": cfg, "validation": validation})
            except Exception as exc:
                self._send_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
            return

        if path == "/api/format-namelist":
            cfg = body.get("config", {})
            validation = validate_topology(cfg)
            raw_text = format_namelist(cfg)
            self._send_json({"raw_text": raw_text, "validation": validation})
            return

        if path == "/api/preview-geometry":
            binary = find_hypermodes_binary()
            if not binary:
                self._send_json(
                    {"error": "hypermodes binary not found. Run 'make' in the repository root first."},
                    status=HTTPStatus.BAD_REQUEST,
                )
                return
            cfg = dict(body.get("config", {}))
            validation = validate_topology(cfg)
            if not validation["valid"]:
                self._send_json({"error": "Invalid topology", "validation": validation}, status=HTTPStatus.BAD_REQUEST)
                return

            # Fast geometry-only run: task=1 on a single point [0, 0] with minimal N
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
            preview_dir = RUNS_DIR / "_geometry_preview"
            preview_dir.mkdir(parents=True, exist_ok=True)
            input_path = preview_dir / "input.dat"
            input_path.write_text(format_namelist(geom_cfg), encoding="utf-8")

            proc = subprocess.run(
                [str(binary), str(input_path)],
                cwd=str(preview_dir),
                capture_output=True,
                text=True,
                timeout=30,
            )
            if proc.returncode != 0:
                self._send_json(
                    {"error": proc.stderr or proc.stdout or "Geometry preview failed."},
                    status=HTTPStatus.INTERNAL_SERVER_ERROR,
                )
                return
            self._send_json({
                "hexagons": parse_hexagon_out(preview_dir / "hexagon.out"),
                "domain": parse_domain_dat(preview_dir / "domain.dat"),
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
            cfg = body.get("config", {})
            raw_override = body.get("raw_text")
            validation = validate_topology(cfg)
            if not validation["valid"]:
                self._send_json({"error": "Invalid topology", "validation": validation}, status=HTTPStatus.BAD_REQUEST)
                return

            run_id = uuid.uuid4().hex[:10]
            work_dir = RUNS_DIR / run_id
            input_text = raw_override if isinstance(raw_override, str) and raw_override.strip() else format_namelist(cfg)
            job = RunJob(run_id, work_dir, cfg)
            with JOBS_LOCK:
                JOBS[run_id] = job
            _launch_job(job, binary, input_text)
            self._send_json({"run_id": run_id, "work_dir": str(work_dir)})
            return

        if path.startswith("/api/run/") and path.endswith("/cancel"):
            run_id = path.split("/")[3]
            with JOBS_LOCK:
                job = JOBS.get(run_id)
            if not job:
                self._send_json({"error": "Run not found."}, status=HTTPStatus.NOT_FOUND)
                return
            with job.lock:
                job.status = "cancelled"
                if job.process and job.process.poll() is None:
                    job.process.terminate()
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
            cfg = dict(body.get("config", {}))
            lam = float(body.get("lambda", 0.0))
            dl = float(body.get("dl", cfg.get("dl", 0.15)))
            run_id = body.get("run_id")

            if run_id and run_id in JOBS:
                plot_dir = JOBS[run_id].work_dir / "_plot_tmp"
            else:
                plot_dir = RUNS_DIR / "_plot_tmp"
            plot_dir.mkdir(parents=True, exist_ok=True)

            # Write single-eigenvalue file for task=5
            eig_file = plot_dir / "eig_single"
            eig_file.write_text(f"{lam:.16g}\n", encoding="utf-8")

            plot_cfg = dict(cfg)
            plot_cfg.update({
                "task": 5,
                "dl": dl,
                "ouf2": "eig_single",
            })
            input_path = plot_dir / "input.dat"
            input_path.write_text(format_namelist(plot_cfg, task_override=5), encoding="utf-8")

            proc = subprocess.run(
                [str(binary), str(input_path)],
                cwd=str(plot_dir),
                capture_output=True,
                text=True,
                timeout=120,
            )
            if proc.returncode != 0:
                self._send_json(
                    {"error": proc.stderr or proc.stdout or "task=5 failed."},
                    status=HTTPStatus.INTERNAL_SERVER_ERROR,
                )
                return

            psi_path = plot_dir / "psi.0001"
            if not psi_path.is_file():
                self._send_json({"error": "psi.0001 was not generated."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return

            psi_data = parse_psi_file(psi_path)
            psi_data["lambda"] = lam
            psi_data["hexagons"] = parse_hexagon_out(plot_dir / "hexagon.out")
            psi_data["domain"] = parse_domain_dat(plot_dir / "domain.dat")
            psi_data["log"] = proc.stdout
            self._send_json(psi_data)
            return

        if path == "/api/load-directory":
            dir_str = body.get("dir", "")
            if not dir_str:
                self._send_json({"error": "Directory path is required."}, status=HTTPStatus.BAD_REQUEST)
                return
            target_dir = Path(dir_str).expanduser().resolve()
            if not target_dir.is_dir():
                self._send_json({"error": f"Directory not found: {target_dir}"}, status=HTTPStatus.NOT_FOUND)
                return
            res = collect_results(target_dir)
            input_file = target_dir / "input.dat"
            if input_file.is_file():
                raw_text = input_file.read_text(encoding="utf-8", errors="replace")
                res["config"] = parse_namelist(raw_text)
                res["raw_text"] = raw_text
            self._send_json(res)
            return

        self._send_json({"error": "Unknown endpoint."}, status=HTTPStatus.NOT_FOUND)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Hypermodes local web GUI.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Bind port (default: 8765)")
    parser.add_argument("--no-browser", action="store_true", help="Do not automatically open a browser tab")
    args = parser.parse_args()

    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    server = ThreadingHTTPServer((args.host, args.port), HypermodesHandler)
    url = f"http://{args.host}:{args.port}"
    print(f"Hypermodes GUI running at {url}")
    print("Press Ctrl+C to stop.")

    if not args.no_browser:
        threading.Timer(0.4, lambda: webbrowser.open(url)).start()

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down Hypermodes GUI...")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
