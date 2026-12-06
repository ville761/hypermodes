"""Tests for the Hypermodes GUI backend (namelist, parsers, and server actions)."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "gui"))

from namelist import format_namelist, parse_namelist, validate_topology  # noqa: E402
from parsers import (  # noqa: E402
    merge_eigenvalue_table,
    parse_domain_dat,
    parse_hexagon_out,
    parse_psi_file,
    parse_sigma_file,
)
from server import collect_results, find_hypermodes_binary, list_examples  # noqa: E402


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

    def test_invalid_topology_detection(self):
        cfg = parse_namelist(
            "&input\ngenus=3\nchart_mode=2\n"
            "ell(1:6)=3,3,3,3,3,3\ntwist(1:6)=0,0,0,0,0,0\n"
            "pants(:,1)=1,1,1\npants(:,2)=2,2,2\npants(:,3)=3,4,5\npants(:,4)=3,4,6\n/"
        )
        res = validate_topology(cfg)
        self.assertFalse(res["valid"])
        self.assertTrue(len(res["errors"]) > 0)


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


class TestGuiBackend(unittest.TestCase):
    def test_list_examples(self):
        examples = list_examples()
        names = {e["name"] for e in examples}
        self.assertIn("bolza_input.dat", names)
        self.assertIn("klein_quartic_input.dat", names)

    def test_end_to_end_bolza_scan_and_plot(self):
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
            res = collect_results(work_dir, proc.stdout)
            self.assertGreaterEqual(len(res["domain"]["polygons"]), 1)
            self.assertGreaterEqual(len(res["eigenvalues"]), 1)
            lam = res["eigenvalues"][0]["lambda"]
            self.assertAlmostEqual(lam, 3.838887, delta=1e-3)

            # Now run task=5 for this single eigenvalue
            (work_dir / "eig_single").write_text(f"{lam:.16g}\n", encoding="utf-8")
            plot_cfg = dict(cfg)
            plot_cfg.update({"task": 5, "dl": 0.3, "ouf2": "eig_single"})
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


if __name__ == "__main__":
    unittest.main()
