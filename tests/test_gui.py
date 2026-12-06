"""Tests for the Hypermodes GUI backend (namelist, runner, hyperbolic tiler, parsers, and HTTP API)."""

import array
import base64
import io
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "gui"))

from hyperbolic import build_surface_model, disk_to_uhp, pullback_to_fundamental  # noqa: E402
from namelist import format_namelist, parse_namelist, validate_topology  # noqa: E402
from parsers import (  # noqa: E402
    merge_eigenvalue_table,
    pack_psi_for_tiler,
    parse_domain_dat,
    parse_hexagon_out,
    parse_psi_file,
    parse_sigma_file,
)
from runner import (  # noqa: E402
    JobManager,
    build_cli_command,
    build_process_env,
    build_spectral_det_command,
    format_cli_preview,
)
from server import HypermodesHandler, collect_results, find_hypermodes_binary, list_examples  # noqa: E402
import server as gui_server  # noqa: E402


class TestNamelist(unittest.TestCase):
    def test_parse_and_validate_all_examples(self):
        examples_dir = REPO_ROOT / "examples"
        inputs = sorted(examples_dir.glob("*_input.dat"))
        self.assertGreater(len(inputs), 0)
        for path in inputs:
            with self.subTest(file=path.name):
                cfg = parse_namelist(path.read_text(encoding="utf-8"))
                res = validate_topology(cfg)
                self.assertTrue(res["valid"], f"{path.name} failed validation: {res['errors']}")

    def test_roundtrip_klein_quartic(self):
        text = (REPO_ROOT / "examples" / "klein_quartic_input.dat").read_text(encoding="utf-8")
        cfg = parse_namelist(text)
        self.assertEqual(cfg["genus"], 3)
        self.assertEqual(cfg["chart_mode"], 2)
        self.assertEqual(len(cfg["ell"]), 6)
        self.assertEqual(len(cfg["pants"]), 4)
        formatted = format_namelist(cfg)
        cfg2 = parse_namelist(formatted)
        self.assertEqual(cfg2["genus"], 3)
        self.assertEqual(cfg2["pants"], cfg["pants"])

    def test_target_err_omits_unset_auto_fields(self):
        cfg = parse_namelist("&input\ntask = 6\ntarget_err = 1e-8\nlam0 = 2.0\nlam1 = 10.0\n/\n")
        self.assertIsNone(cfg["N"])
        self.assertIsNone(cfg["nb1"])
        self.assertIsNone(cfg["nr"])
        self.assertIsNone(cfg["dlam1"])
        formatted = format_namelist(cfg)
        self.assertIn("target_err = 1.000000e-08", formatted)
        self.assertNotIn("\nN =", formatted)
        self.assertNotIn("\nnb1 =", formatted)
        self.assertNotIn("\nnr =", formatted)
        self.assertNotIn("\ndlam1 =", formatted)

        # Explicit override is preserved while others stay omitted
        cfg["N"] = 30
        formatted2 = format_namelist(cfg)
        self.assertIn("N = 30", formatted2)
        self.assertNotIn("\nnb1 =", formatted2)

    def test_zero_values_preserved_and_validation_rules(self):
        cfg = parse_namelist("&input\ntask = 1\nlam0 = 0.0\nlam1 = 5.0\ndlam2 = 0.0\natol = 0.0\n/\n")
        self.assertEqual(cfg["lam0"], 0.0)
        self.assertEqual(cfg["dlam2"], 0.0)
        self.assertEqual(cfg["atol"], 0.0)
        res = validate_topology(cfg)
        self.assertTrue(res["valid"], res["errors"])

        bad = dict(cfg)
        bad["lam1"] = -1.0
        bad["target_err"] = 1.5
        bad_res = validate_topology(bad)
        self.assertFalse(bad_res["valid"])
        self.assertGreaterEqual(len(bad_res["errors"]), 2)

    def test_invalid_topology_detection(self):
        cfg = parse_namelist(
            "&input\ngenus=3\nchart_mode=2\n"
            "ell(1:6)=3,3,3,3,3,3\ntwist(1:6)=0,0,0,0,0,0\n"
            "pants(:,1)=1,1,1\npants(:,2)=2,2,2\npants(:,3)=3,4,5\npants(:,4)=3,4,6\n/"
        )
        res = validate_topology(cfg)
        self.assertFalse(res["valid"])
        self.assertTrue(len(res["errors"]) > 0)


class TestCliRunner(unittest.TestCase):
    def test_build_cli_command_safe_array(self):
        cmd = build_cli_command(
            Path("/tmp/my dir/hypermodes"),
            Path("/tmp/my dir/input.dat"),
            overrides={"task": 6, "rc": -0.8, "bisec": True, "ouf": "sig_custom"},
        )
        self.assertEqual(
            cmd,
            [
                "/tmp/my dir/hypermodes",
                "/tmp/my dir/input.dat",
                "--task", "6",
                "--rc", "-0.8",
                "--bisec", "true",
                "--ouf", "sig_custom",
            ],
        )
        env, env_ov = build_process_env(omp_threads=4)
        self.assertEqual(env["OMP_NUM_THREADS"], "4")
        preview = format_cli_preview(cmd, env_overrides=env_ov)
        self.assertIn("OMP_NUM_THREADS=4", preview)
        self.assertIn("'/tmp/my dir/hypermodes'", preview)

    def test_build_cli_command_rejects_unsafe_inputs(self):
        with self.assertRaises(ValueError):
            build_cli_command("./hypermodes", "input.dat", overrides={"unknown_flag": 1})
        with self.assertRaises(ValueError):
            build_cli_command("./hypermodes", "input\n.dat")
        with self.assertRaises(ValueError):
            build_cli_command("./hypermodes", "input.dat", overrides={"rc": float("nan")})
        with self.assertRaises(ValueError):
            build_process_env(omp_threads=0)

    def test_build_spectral_det_command_validation(self):
        cmd = build_spectral_det_command(
            "python3",
            "scripts/spectral_determinant.py",
            "eig.000",
            genus=3,
            fmt="eig",
            t0_min=0.08,
            t0_max=0.35,
            sweep=True,
            tail_correct=True,
            systole=3.9359,
        )
        self.assertIn("--genus", cmd)
        self.assertIn("3", cmd)
        self.assertIn("--sweep", cmd)
        self.assertIn("--tail-correct", cmd)
        self.assertIn("--systole", cmd)

        with self.assertRaises(ValueError):
            build_spectral_det_command("python3", "s.py", "eig.000", genus=1)
        with self.assertRaises(ValueError):
            build_spectral_det_command("python3", "s.py", "eig.000", genus=2, fmt="bad")
        with self.assertRaises(ValueError):
            build_spectral_det_command("python3", "s.py", "eig.000", genus=2, t0_min=0.4, t0_max=0.1)

    def test_job_manager_exit_code_stderr_and_cancellation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mgr = JobManager(Path(tmpdir))

            # 1. Failing job captures stderr & non-zero exit code separately from stdout
            fail_job = mgr.launch(
                binary=Path(sys.executable),
                work_dir=Path(tmpdir) / "fail_case",
                input_filename="script.py",
                input_text="import sys\nprint('hello stdout')\nprint('warn stderr', file=sys.stderr)\nsys.exit(3)\n",
                config={"task": 1},
            )
            self.assertTrue(fail_job.wait(timeout=10.0))
            self.assertEqual(fail_job.status, "failed")
            self.assertEqual(fail_job.exit_code, 3)
            self.assertIn("hello stdout", fail_job.stdout_text())
            self.assertIn("warn stderr", fail_job.stderr_text())
            self.assertTrue(any("warn stderr" in w for w in fail_job.warnings))

            # 2. Cancellable long-running job terminates promptly
            slow_job = mgr.launch(
                binary=Path(sys.executable),
                work_dir=Path(tmpdir) / "slow_case",
                input_filename="sleep.py",
                input_text="import time\nprint('started', flush=True)\ntime.sleep(30)\n",
                config={"task": 1},
            )
            # Wait briefly for process startup then cancel
            self.assertTrue(mgr.cancel(slow_job.run_id))
            self.assertTrue(slow_job.wait(timeout=10.0))
            self.assertEqual(slow_job.status, "cancelled")


class TestHyperbolicModel(unittest.TestCase):
    def test_disk_pullback_convergence_all_topologies(self):
        cases = [
            ("bolza", parse_namelist((REPO_ROOT / "examples" / "bolza_input.dat").read_text(encoding="utf-8"))),
            ("klein", parse_namelist((REPO_ROOT / "examples" / "klein_quartic_input.dat").read_text(encoding="utf-8"))),
            ("bring", parse_namelist((REPO_ROOT / "examples" / "bring_input.dat").read_text(encoding="utf-8"))),
            (
                "dumbbell",
                parse_namelist(
                    "&input\ngenus=2\nchart_mode=2\n"
                    "ell(1:3)=4.70863671144199,3.0,3.0\ntwist(1:3)=0.2,-0.3,0.15\n"
                    "pants(:,1)=1,2,2\npants(:,2)=1,3,3\n/"
                ),
            ),
        ]
        for name, cfg in cases:
            with self.subTest(surface=name):
                model = build_surface_model(cfg)
                self.assertEqual(len(model["connected_domain"]), 2 * cfg["genus"] - 2)
                # Verify spanning-tree connected domain places distinct polygons (not stacked identically)
                centroids = []
                for poly in model["connected_domain"]:
                    xs = [p[0] for p in poly["vertices"]]
                    ys = [p[1] for p in poly["vertices"]]
                    centroids.append((sum(xs) / len(xs), sum(ys) / len(ys)))
                for i in range(len(centroids)):
                    for j in range(i + 1, len(centroids)):
                        dist = math.hypot(centroids[i][0] - centroids[j][0], centroids[i][1] - centroids[j][1])
                        self.assertGreater(dist, 1e-2, f"{name}: polygons {i} and {j} overlap identically")

                tiler = model["tiler"]
                for ir in range(1, 10):
                    r = 0.95 * ir / 9.0
                    for ia in range(12):
                        ang = 2.0 * math.pi * ia / 12.0
                        z = disk_to_uhp(r * math.cos(ang), r * math.sin(ang))
                        res = pullback_to_fundamental(tiler, z, max_steps=100)
                        self.assertIsNotNone(res, f"{name}: pullback failed at r={r:.2f}, ang={ang:.2f}")


class TestParsers(unittest.TestCase):
    def test_example_outputs(self):
        examples_dir = REPO_ROOT / "examples"
        hex_blocks = parse_hexagon_out(examples_dir / "hexagon.out")
        self.assertGreaterEqual(len(hex_blocks), 1)
        dom = parse_domain_dat(examples_dir / "domain.dat")
        self.assertGreaterEqual(len(dom["polygons"]), 1)
        sig = parse_sigma_file(examples_dir / "sig.000")
        self.assertGreater(len(sig["rows"]), 0)
        eig = parse_sigma_file(examples_dir / "eig.000")
        merged = merge_eigenvalue_table(eig, {"headers": [], "rows": []}, {"headers": [], "rows": []})
        self.assertEqual(len(merged), len(eig["rows"]))


class TestGuiBackendAndHttp(unittest.TestCase):
    def test_list_examples(self):
        examples = list_examples()
        names = {e["name"] for e in examples}
        self.assertIn("bolza_input.dat", names)
        self.assertIn("klein_quartic_input.dat", names)

    def test_end_to_end_bolza_scan_and_packed_tiler_plot(self):
        binary = find_hypermodes_binary()
        if binary is None:
            self.skipTest("hypermodes binary not built")

        cfg = parse_namelist((REPO_ROOT / "examples" / "bolza_input.dat").read_text(encoding="utf-8"))
        cfg["lam0"] = 3.5
        cfg["lam1"] = 4.2
        cfg["task"] = 6
        cfg["N"] = 24
        cfg["nb1"] = 16
        cfg["nr"] = 8

        with tempfile.TemporaryDirectory() as tmpdir:
            work_dir = Path(tmpdir)
            inp = work_dir / "input.dat"
            inp.write_text(format_namelist(cfg), encoding="utf-8")
            proc = subprocess.run(
                [str(binary), str(inp)],
                cwd=str(work_dir),
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)
            res = collect_results(work_dir, proc.stdout, config=cfg)
            self.assertGreaterEqual(len(res["domain"]["polygons"]), 1)
            self.assertGreaterEqual(len(res["eigenvalues"]), 1)
            lam = res["eigenvalues"][0]["lambda"]
            self.assertAlmostEqual(lam, 3.838887, delta=1e-3)

            (work_dir / "eig_single").write_text(f"{lam:.16g}\n", encoding="utf-8")
            plot_cfg = dict(cfg)
            plot_cfg.update({"task": 5, "dl": 0.2, "ouf2": "eig_single"})
            plot_inp = work_dir / "plot_input.dat"
            plot_inp.write_text(format_namelist(plot_cfg, task_override=5), encoding="utf-8")
            proc2 = subprocess.run(
                [str(binary), str(plot_inp)],
                cwd=str(work_dir),
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc2.returncode, 0, proc2.stderr or proc2.stdout)
            psi = parse_psi_file(work_dir / "psi.0001")
            self.assertGreater(psi["n_points"], 10)
            self.assertGreaterEqual(psi["n_modes"], 1)

            # Verify packed tiler grids decode cleanly with finite interior samples
            model = build_surface_model(cfg)
            packed = pack_psi_for_tiler(psi, model)
            self.assertEqual(len(packed["pants_grids"]), 2)
            for pg in packed["pants_grids"]:
                self.assertGreater(pg["nx"], 2)
                self.assertGreater(pg["ny"], 2)
                raw_bytes = base64.b64decode(pg["modes_f32_b64"][0])
                arr = array.array("f")
                arr.frombytes(raw_bytes)
                finite_vals = [v for v in arr if math.isfinite(v)]
                self.assertGreater(len(finite_vals), 10)

    def test_http_endpoints_and_static_security(self):
        def dispatch(method: str, path: str, body: dict | None = None) -> tuple[int, dict, bytes]:
            raw_body = json.dumps(body).encode("utf-8") if body is not None else b""
            headers = f"{method} {path} HTTP/1.1\r\nHost: localhost\r\n"
            if body is not None:
                headers += f"Content-Type: application/json\r\nContent-Length: {len(raw_body)}\r\n"
            raw_req = headers.encode("ascii") + b"\r\n" + raw_body

            class _FakeSocket:
                def __init__(self, data: bytes) -> None:
                    self._r = io.BytesIO(data)
                    self._w = io.BytesIO()

                def makefile(self, mode: str, *_args, **_kwargs):
                    return self._r if "r" in mode else self._w

                def sendall(self, data: bytes) -> None:
                    self._w.write(data)

                def close(self) -> None:
                    pass

            sock = _FakeSocket(raw_req)
            HypermodesHandler(sock, ("127.0.0.1", 0), None)
            resp_bytes = sock._w.getvalue()
            head_raw, _, payload = resp_bytes.partition(b"\r\n\r\n")
            head_lines = head_raw.decode("iso-8859-1").splitlines()
            status = int(head_lines[0].split()[1])
            resp_headers = {}
            for ln in head_lines[1:]:
                if ":" in ln:
                    k, v = ln.split(":", 1)
                    resp_headers[k.strip().lower()] = v.strip()
            return status, resp_headers, payload

        code, _, raw = dispatch("GET", "/api/status")
        self.assertEqual(code, 200)
        status = json.loads(raw.decode("utf-8"))
        self.assertIn("binary_found", status)
        self.assertIn("examples", status)

        code, _, raw = dispatch("GET", "/api/example?name=klein_quartic_input.dat")
        self.assertEqual(code, 200)
        ex = json.loads(raw.decode("utf-8"))
        self.assertEqual(ex["config"]["genus"], 3)
        self.assertIn("surface_model", ex)
        self.assertIn("cli_preview", ex)
        self.assertEqual(len(ex["surface_model"]["connected_domain"]), 4)

        # Static path traversal must be blocked
        code, _, _ = dispatch("GET", "/../server.py")
        self.assertEqual(code, 404)

        # Static index and new scripts serve cleanly
        for asset in ("/", "/styles.css", "/topology.js", "/disk_tiler.js", "/app.js"):
            code, _, payload = dispatch("GET", asset)
            self.assertEqual(code, 200, f"Failed serving {asset}")
            self.assertGreater(len(payload), 100)

        # Directory browser endpoint
        code, _, raw = dispatch("GET", "/api/browse-dirs")
        self.assertEqual(code, 200)
        dirs = json.loads(raw.decode("utf-8"))
        self.assertIn("current", dirs)
        self.assertIn("subdirs", dirs)

        # Preview geometry endpoint
        code, _, raw = dispatch("POST", "/api/preview-geometry", {"config": ex["config"]})
        self.assertEqual(code, 200)
        prev = json.loads(raw.decode("utf-8"))
        self.assertEqual(len(prev["surface_model"]["connected_domain"]), 4)

        # Spectral determinant endpoint on Bolza reference spectrum (exact benchmark ~ 4.72273)
        code, _, raw = dispatch(
            "POST",
            "/api/spectral-determinant",
            {
                "source": "reference:bolza_eigen.dat",
                "genus": 2,
                "t0_min": 0.08,
                "t0_max": 0.30,
                "tail_correct": True,
                "systole": 3.057142,
            },
        )
        self.assertEqual(code, 200, raw.decode("utf-8", errors="replace"))
        sd = json.loads(raw.decode("utf-8"))
        self.assertTrue(sd["ok"])
        self.assertAlmostEqual(sd["summary"]["det"], 4.72273, delta=2e-2)
        self.assertEqual(len(sd["curve"]), 61)
        self.assertIn("spectral_determinant.py", sd["cli_preview"])

        # Health check endpoint
        code, _, raw = dispatch("GET", "/healthz")
        self.assertEqual(code, 200)
        hz = json.loads(raw.decode("utf-8"))
        self.assertIn("binary_found", hz)
        self.assertIn("cloud_mode", hz)

        # Cloud-mode path sandboxing blocks arbitrary host paths while allowing examples/
        orig_cloud = gui_server.CLOUD_MODE
        try:
            gui_server.CLOUD_MODE = True
            code, _, _ = dispatch("POST", "/api/load-directory", {"dir": "/etc"})
            self.assertEqual(code, 403)
            code, _, _ = dispatch("POST", "/api/load-directory", {"dir": str(REPO_ROOT / "src")})
            self.assertEqual(code, 403)
            code, _, _ = dispatch("POST", "/api/load-directory", {"dir": str(REPO_ROOT / "examples")})
            self.assertEqual(code, 200)

            code, _, raw = dispatch("GET", "/api/browse-dirs?path=/etc")
            self.assertEqual(code, 200)
            browsed = json.loads(raw.decode("utf-8"))
            self.assertEqual(browsed["current"], str(gui_server.RUNS_DIR.resolve()))
            self.assertIsNone(browsed["parent"])

            _, omp_clamped = gui_server._cli_overrides_from_config({"omp_threads": 9999})
            self.assertLessEqual(omp_clamped, os.cpu_count() or 1)
        finally:
            gui_server.CLOUD_MODE = orig_cloud

        # Spectral determinant endpoint on inline table pairs
        code, _, raw = dispatch(
            "POST",
            "/api/spectral-determinant",
            {
                "source": "table",
                "genus": 2,
                "eigenvalues": [
                    {"lambda": 3.838887, "mult": 3},
                    {"lambda": 5.353601, "mult": 4},
                    {"lambda": 8.249555, "mult": 2},
                ],
                "t0_min": 0.1,
                "t0_max": 0.4,
                "tail_correct": True,
            },
        )
        self.assertEqual(code, 200, raw.decode("utf-8", errors="replace"))
        sd_tbl = json.loads(raw.decode("utf-8"))
        self.assertTrue(sd_tbl["ok"])
        self.assertEqual(sd_tbl["summary"]["n_distinct"], 3)
        self.assertEqual(sd_tbl["summary"]["n_total"], 9)


if __name__ == "__main__":
    unittest.main()
