import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parent.parent
HYPERMODES_BIN = Path(os.environ.get("HYPERMODES_BIN", REPO_ROOT / "hypermodes"))

BOLZA_PARAMS = """ell1 = 4.8969048953561515800106198272717
ell2 = 3.0571418389619963225449123695873
ell3 = 3.0571418389619963225449123695873
t1 = 0.5
t2 = 0.0
t3 = 0.0"""


def parse_float_tokens(line):
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in line.split()]


def data_lines(text):
    return [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]


def run_hypermodes(namelist_body, extra_files=None, timeout=60):
    if not HYPERMODES_BIN.exists():
        raise FileNotFoundError(f"hypermodes binary not found at {HYPERMODES_BIN}")

    with tempfile.TemporaryDirectory(prefix="hypermodes_cli_") as tmpdir:
        tmp = Path(tmpdir)
        (tmp / "input.dat").write_text(f"&input\n{namelist_body.strip()}\n/\n")
        if extra_files:
            for name, content in extra_files.items():
                (tmp / name).write_text(content)

        proc = subprocess.run(
            [str(HYPERMODES_BIN)],
            cwd=tmp,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        outputs = {}
        for p in tmp.iterdir():
            if p.is_file():
                outputs[p.name] = p.read_text()
        return proc, outputs


class HypermodesCLITests(unittest.TestCase):
    def test_bolza_task1_eigenvalues_and_multiplicities(self):
        proc, outputs = run_hypermodes(
            f"""
task = 1
{BOLZA_PARAMS}
N = 35
nb1 = 20
nr = 10
lam0 = 0.0
lam1 = 9.0
dlam1 = 0.001
dlam2 = 0.1
nsig = 5
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for fname in ("sig.000", "eig.000", "hexagon.out", "domain.dat"):
            self.assertIn(fname, outputs)
            self.assertTrue(outputs[fname].strip(), f"{fname} was empty")

        eig_lines = data_lines(outputs["eig.000"])
        expected = [
            (3.83888725884306, 3),
            (5.35360134118940, 4),
            (8.24955481520689, 2),
        ]
        self.assertEqual(len(eig_lines), len(expected))
        for ln, (lam_exp, mult) in zip(eig_lines, expected):
            vals = parse_float_tokens(ln)
            self.assertAlmostEqual(vals[0], lam_exp, delta=1.0e-10)
            sigs = vals[1:]
            for s in sigs[:mult]:
                self.assertLess(s, 1.0e-7)
            self.assertGreater(sigs[mult], 0.1)

    def test_task2_eigenvectors(self):
        proc, outputs = run_hypermodes(
            f"""
task = 2
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 10
nsig = 5
sig0 = 0.1
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": "3.83888725884306\n"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("v.0001", outputs)
        lines = [ln for ln in outputs["v.0001"].splitlines() if ln.strip()]
        self.assertEqual(len(lines), 2 * (2 * 25 + 1))
        for ln in lines:
            parts = ln.split()
            int(parts[0])
            floats = parse_float_tokens(" ".join(parts[1:]))
            self.assertEqual(len(floats), 6)
            self.assertTrue(all(math.isfinite(x) for x in floats))
        self.assertIn("error_estimates", outputs)
        err_vals = parse_float_tokens(data_lines(outputs["error_estimates"])[0])
        self.assertEqual(len(err_vals), 10)
        errs = err_vals[1:6]
        for e in errs[:3]:
            self.assertLess(e, 1.0e-4)
        for e in errs[3:]:
            self.assertGreater(e, 1.0)
        self.assertEqual(int(round(err_vals[6])), 3)
        self.assertGreater(err_vals[7], 1.0e5)
        self.assertGreater(err_vals[8], 0.99)
        self.assertGreater(err_vals[9], 0.0)
        self.assertLess(err_vals[9], 5.0)

    def test_task3_refinement(self):
        proc, outputs = run_hypermodes(
            f"""
task = 3
{BOLZA_PARAMS}
N = 35
nb1 = 20
nr = 10
dlam1 = 0.002
nbi = 7
nsig = 5
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig.000": "3.8385\n"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("eig2.000", outputs)
        vals = parse_float_tokens(data_lines(outputs["eig2.000"])[0])
        self.assertAlmostEqual(vals[0], 3.83888725884306, delta=1.0e-9)
        self.assertLess(vals[1], 1.0e-8)

    def test_task4_error_estimates(self):
        proc, outputs = run_hypermodes(
            f"""
task = 4
{BOLZA_PARAMS}
N = 35
nb1 = 20
nr = 10
nsig = 5
sig0 = 0.1
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": "3.83888725884306\n"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("error_estimates", outputs)
        vals = parse_float_tokens(data_lines(outputs["error_estimates"])[0])
        self.assertEqual(len(vals), 10)
        errs = vals[1:6]
        for e in errs[:3]:
            self.assertLess(e, 1.0e-5)
        for e in errs[3:]:
            self.assertGreater(e, 1.0)
        self.assertEqual(int(round(vals[6])), 3)
        self.assertGreater(vals[7], 1.0e5)
        self.assertGreater(vals[8], 0.99)
        self.assertGreater(vals[9], 0.0)
        self.assertLess(vals[9], 5.0)

    def test_task5_plot(self):
        proc, outputs = run_hypermodes(
            f"""
task = 5
{BOLZA_PARAMS}
N = 20
nb1 = 14
nr = 8
nsig = 4
sig0 = 0.1
dl = 0.5
tans = .true.
rtol = 1.0e-10
atol = 1.0e-10
""",
            extra_files={"eig": "3.83888725884306\n"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("psi-data", outputs)
        self.assertIn("psi.0001", outputs)
        self.assertTrue(outputs["psi-data"].strip())
        psi_lines = [ln for ln in outputs["psi.0001"].splitlines() if ln.strip()]
        self.assertTrue(psi_lines)
        for ln in psi_lines[:20]:
            vals = parse_float_tokens(ln)
            self.assertTrue(all(math.isfinite(x) for x in vals))
        self.assertTrue(
            any(abs(v) > 1.0e-3 for ln in psi_lines for v in parse_float_tokens(ln)[2:]),
            "Expected non-zero eigenfunction amplitude in psi.0001",
        )

    def test_twisted_surface_smoke(self):
        twist_params = """
ell1 = 4.896904895356152
ell2 = 3.057141838961996
ell3 = 3.057141838961996
t1 = 0.25
t2 = 0.3
t3 = 0.4
"""
        proc, outputs = run_hypermodes(
            f"""
task = 1
{twist_params}
N = 25
nb1 = 16
nr = 10
lam0 = 1.5
lam1 = 6.0
dlam1 = 0.02
dlam2 = 0.3
nsig = 4
nbi = 7
sig0 = 0.1
bisec = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        sig_lines = data_lines(outputs["sig.000"])
        self.assertTrue(sig_lines)
        for ln in sig_lines:
            vals = parse_float_tokens(ln)
            self.assertTrue(all(math.isfinite(x) and x >= 0.0 for x in vals))
        eig_lines = data_lines(outputs["eig.000"])
        self.assertTrue(eig_lines, "Expected at least one eigenvalue on twisted surface")
        eig_vals = parse_float_tokens(eig_lines[0])
        lam0_found = eig_vals[0]
        self.assertLess(eig_vals[1], 1.0e-7)

        proc2, out2 = run_hypermodes(
            f"""
task = 2
{twist_params}
N = 25
nb1 = 16
nr = 10
nsig = 4
sig0 = 0.1
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": f"{lam0_found:.15f}\n"},
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("v.0001", out2)

        proc4, out4 = run_hypermodes(
            f"""
task = 4
{twist_params}
N = 25
nb1 = 16
nr = 10
nsig = 4
sig0 = 0.1
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": f"{lam0_found:.15f}\n"},
        )
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        err_vals = parse_float_tokens(data_lines(out4["error_estimates"])[0])
        self.assertLess(err_vals[1], 1.0e-5)

    def test_negative_invalid_parameters(self):
        bad_inputs = [
            ("negative ell1", "ell1 = -1.0"),
            ("nr too small", "nr = 1"),
            ("nb1 too small", "nb1 = 1"),
            ("nonpositive rtol", "rtol = 0.0"),
            ("unknown task", "task = 99"),
            ("inverted lambda bounds", "task = 1\nlam0 = 10.0\nlam1 = 5.0"),
            ("nonpositive dl in task 5", "task = 5\ndl = -0.1"),
            ("malformed namelist", "broken = ???"),
        ]
        for label, body in bad_inputs:
            with self.subTest(label=label):
                proc, _ = run_hypermodes(body)
                self.assertNotEqual(proc.returncode, 0)
                self.assertTrue(proc.stderr.strip(), f"Expected stderr output for {label}")

    def test_negative_missing_and_empty_eigenvalue_files(self):
        for task in (2, 4):
            with self.subTest(missing_task=task):
                proc, _ = run_hypermodes(f"task = {task}")
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("Cannot open", proc.stderr)

        proc, _ = run_hypermodes("task = 2", extra_files={"eig": ""})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("No eigenvalues", proc.stderr)

    def test_warnings_on_stderr(self):
        proc1, _ = run_hypermodes(
            """
task = 1
N = 35
nb1 = 16
lam0 = 3.8
lam1 = 3.85
dlam1 = 0.05
bisec = .false.
"""
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        self.assertIn("Warning in surface::init", proc1.stderr)

        proc2, _ = run_hypermodes(
            """
task = 2
N = 20
nb1 = 14
nr = 8
nsig = 4
sig0 = 0.01
""",
            extra_files={"eig": "2.0\n"},
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("Warning in writeevec", proc2.stderr)

    def test_multichart_bolza_tasks(self):
        common = f"""
genus = 2
chart_mode = 1
{BOLZA_PARAMS}
N = 28
nb1 = 32
nr = 10
nsig = 5
sig0 = 0.1
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        proc1, out1 = run_hypermodes(
            f"""
task = 1
{common}
lam0 = 3.2
lam1 = 4.5
dlam1 = 0.005
dlam2 = 0.15
nbi = 7
bisec = .true.
"""
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        eig_lines = data_lines(out1["eig.000"])
        self.assertEqual(len(eig_lines), 1)
        vals = parse_float_tokens(eig_lines[0])
        self.assertAlmostEqual(vals[0], 3.83888725884306, delta=1.0e-8)
        self.assertTrue(all(s < 1.0e-7 for s in vals[1:4]))
        self.assertGreater(vals[4], 0.1)

        eig_str = f"{vals[0]:.15f}\n"
        proc2, out2 = run_hypermodes(f"task = 2\n{common}", extra_files={"eig": eig_str})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        v_lines = [ln for ln in out2["v.0001"].splitlines() if ln.strip()]
        self.assertEqual(len(v_lines), 2 * 2 * (2 * 28 + 1))
        self.assertIn("error_estimates", out2)
        err_vals2 = parse_float_tokens(data_lines(out2["error_estimates"])[0])
        self.assertEqual(len(err_vals2), 10)

        proc4, out4 = run_hypermodes(f"task = 4\n{common}", extra_files={"eig": eig_str})
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        err_vals = parse_float_tokens(data_lines(out4["error_estimates"])[0])
        self.assertEqual(len(err_vals), 10)
        self.assertTrue(all(e < 1.0e-4 for e in err_vals[1:4]))
        self.assertGreater(err_vals[4], 1.0)
        self.assertEqual(int(round(err_vals[6])), 3)
        self.assertGreater(err_vals[7], 1.0e5)
        self.assertGreater(err_vals[8], 0.99)
        self.assertGreater(err_vals[9], 0.0)
        self.assertLess(err_vals[9], 5.0)
        for e2, e4 in zip(err_vals2, err_vals):
            self.assertAlmostEqual(e2, e4, delta=1.0e-12)

        proc5, out5 = run_hypermodes(f"task = 5\n{common}\ndl = 0.5", extra_files={"eig": eig_str})
        self.assertEqual(proc5.returncode, 0, proc5.stderr)
        psi_lines = [ln for ln in out5["psi.0001"].splitlines() if ln.strip()]
        self.assertTrue(psi_lines)
        self.assertTrue(any(abs(x) > 1.0e-3 for ln in psi_lines for x in parse_float_tokens(ln)[2:]))

    def test_genus2_dumbbell_matches_theta(self):
        theta_cfg = """
task = 1
genus = 2
chart_mode = 1
ell(1:3) = 5.0, 3.0, 3.0
twist(1:3) = 0.0, 0.0, 0.0
pants(:, 1) = 1, 3, 2
pants(:, 2) = 1, 2, 3
N = 24
nb1 = 28
nr = 10
lam0 = 0.5
lam1 = 5.0
dlam1 = 0.005
dlam2 = 0.1
nsig = 4
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        dumbbell_cfg = theta_cfg.replace(
            "ell(1:3) = 5.0, 3.0, 3.0", "ell(1:3) = 4.70863671144199, 3.0, 3.0"
        ).replace(
            "pants(:, 1) = 1, 3, 2\npants(:, 2) = 1, 2, 3",
            "pants(:, 1) = 1, 2, 2\npants(:, 2) = 1, 3, 3",
        )
        proc_th, out_th = run_hypermodes(theta_cfg)
        proc_db, out_db = run_hypermodes(dumbbell_cfg)
        self.assertEqual(proc_th.returncode, 0, proc_th.stderr)
        self.assertEqual(proc_db.returncode, 0, proc_db.stderr)

        eigs_th = [parse_float_tokens(ln) for ln in data_lines(out_th["eig.000"])]
        eigs_db = [parse_float_tokens(ln) for ln in data_lines(out_db["eig.000"])]
        self.assertGreaterEqual(len(eigs_th), 2)
        self.assertEqual(len(eigs_th), len(eigs_db))
        for r_th, r_db in zip(eigs_th, eigs_db):
            self.assertAlmostEqual(r_th[0], r_db[0], delta=1.0e-6)
            mult_th = sum(1 for s in r_th[1:] if s < 1.0e-5)
            mult_db = sum(1 for s in r_db[1:] if s < 1.0e-5)
            self.assertEqual(mult_th, mult_db)
            self.assertGreaterEqual(mult_th, 1)

    def test_klein_quartic_ground_state_option_b_and_a(self):
        base_cfg = """
genus = 3
chart_mode = {mode}
ell(1:6) = 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033
twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 5, 4
pants(:, 3) = 2, 4, 6
pants(:, 4) = 3, 6, 5
N = 20
nb1 = 24
nr = 10
nsig = 10
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        proc_b, out_b = run_hypermodes(
            base_cfg.format(mode=2)
            + "task = 1\nlam0 = 2.5\nlam1 = 2.9\ndlam1 = 0.01\ndlam2 = 0.1\nnbi = 7\n"
        )
        proc_a, out_a = run_hypermodes(
            base_cfg.format(mode=1)
            + "task = 1\nlam0 = 2.5\nlam1 = 2.9\ndlam1 = 0.01\ndlam2 = 0.1\nnbi = 7\n"
        )
        self.assertEqual(proc_b.returncode, 0, proc_b.stderr)
        self.assertEqual(proc_a.returncode, 0, proc_a.stderr)
        eigs_b = [parse_float_tokens(ln) for ln in data_lines(out_b["eig.000"])]
        eigs_a = [parse_float_tokens(ln) for ln in data_lines(out_a["eig.000"])]
        self.assertEqual(len(eigs_b), 1)
        self.assertEqual(len(eigs_a), 1)
        lam_b = eigs_b[0][0]
        lam_a = eigs_a[0][0]
        self.assertAlmostEqual(lam_b, lam_a, delta=1.0e-6)
        self.assertAlmostEqual(lam_b, 2.677933, delta=1.0e-4)
        self.assertEqual(sum(1 for s in eigs_b[0][1:] if s < 1.0e-4), 8)
        self.assertEqual(sum(1 for s in eigs_a[0][1:] if s < 1.0e-4), 8)
        self.assertGreater(eigs_b[0][9], 0.1)

        eig_str = f"{lam_b:.15f}\n"
        proc_b4, out_b4 = run_hypermodes(
            base_cfg.format(mode=2) + "task = 4\n",
            extra_files={"eig": eig_str},
        )
        self.assertEqual(proc_b4.returncode, 0, proc_b4.stderr)
        err_vals = parse_float_tokens(data_lines(out_b4["error_estimates"])[0])
        self.assertEqual(len(err_vals), 15)
        errs = err_vals[1:11]
        self.assertTrue(all(e < 1.0e-2 for e in errs[:8]))
        self.assertGreater(errs[8], 1.0)
        self.assertEqual(int(round(err_vals[11])), 8)
        self.assertGreater(err_vals[13], 0.5)

        proc_b5, out_b5 = run_hypermodes(
            base_cfg.format(mode=2) + "task = 5\ndl = 0.5\n",
            extra_files={"eig": eig_str},
        )
        self.assertEqual(proc_b5.returncode, 0, proc_b5.stderr)
        self.assertIn("domain.dat", out_b5)
        self.assertIn("psi.0001", out_b5)
        psi_rows = [ln for ln in out_b5["psi.0001"].splitlines() if ln.strip()]
        self.assertGreater(len(psi_rows), 50)
        first_vals = parse_float_tokens(psi_rows[0])
        self.assertEqual(len(first_vals), 10)  # (x, y) + 8 orthonormal eigenfunctions
        self.assertTrue(any(abs(x) > 1.0e-3 for ln in psi_rows for x in parse_float_tokens(ln)[2:]))

    def test_bring_surface_ground_state(self):
        proc, out = run_hypermodes(
            """
task = 1
genus = 4
chart_mode = 2
ell(1:9) = 6.367650371430214, 6.367650371430214, 6.367650371430214, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653
twist(1:9) = 0.0, 0.0, 0.0, 0.25, 0.25, 0.25, -0.25, -0.25, -0.25
pants(:, 1) = 1, 4, 6
pants(:, 2) = 1, 7, 9
pants(:, 3) = 2, 5, 4
pants(:, 4) = 2, 8, 7
pants(:, 5) = 3, 6, 5
pants(:, 6) = 3, 9, 8
N = 22
nb1 = 18
nr = 8
lam0 = 1.8
lam1 = 2.05
dlam1 = 0.01
dlam2 = 0.1
nsig = 8
nbi = 7
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        eigs = [parse_float_tokens(ln) for ln in data_lines(out["eig.000"])]
        self.assertEqual(len(eigs), 1)
        self.assertAlmostEqual(eigs[0][0], 1.91690, delta=5.0e-4)
        self.assertTrue(all(s < 1.0e-4 for s in eigs[0][1:7]))
        self.assertGreater(eigs[0][7], 0.1)

    def test_genus5_cube_cover_of_bolza(self):
        base_cfg = """
task = 1
genus = 5
chart_mode = 2
ell(1:4) = 4.89690489535615158, 4.89690489535615158, 4.89690489535615158, 4.89690489535615158
ell(5:12) = 3.05714183896199632, 3.05714183896199632, 3.05714183896199632, 3.05714183896199632, 3.05714183896199632, 3.05714183896199632, 3.05714183896199632, 3.05714183896199632
twist(1:4) = 0.5, 0.5, 0.5, 0.5
twist(5:12) = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
pants(:, 1) = 1, 9, 5
pants(:, 2) = 1, 6, 10
pants(:, 3) = 2, 11, 7
pants(:, 4) = 2, 8, 12
pants(:, 5) = 3, 10, 8
pants(:, 6) = 3, 7, 9
pants(:, 7) = 4, 12, 6
pants(:, 8) = 4, 5, 11
N = 26
nb1 = 20
nr = 10
nsig = 8
sig0 = 0.05
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        proc0, out0 = run_hypermodes(
            base_cfg + "lam0 = 0.70\nlam1 = 0.85\ndlam1 = 0.01\ndlam2 = 0.1\nnbi = 7\nbisec = .true.\n"
        )
        self.assertEqual(proc0.returncode, 0, proc0.stderr)
        eigs0 = [parse_float_tokens(ln) for ln in data_lines(out0["eig.000"])]
        self.assertEqual(len(eigs0), 1)
        self.assertAlmostEqual(eigs0[0][0], 0.7734715, delta=1.0e-5)
        self.assertTrue(all(s < 1.0e-6 for s in eigs0[0][1:3]))
        self.assertGreater(eigs0[0][3], 0.1)

        proc1, out1 = run_hypermodes(
            base_cfg + "lam0 = 3.75\nlam1 = 3.92\ndlam1 = 0.01\ndlam2 = 0.1\nnbi = 7\nbisec = .true.\n"
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        eigs1 = [parse_float_tokens(ln) for ln in data_lines(out1["eig.000"])]
        self.assertEqual(len(eigs1), 1)
        self.assertAlmostEqual(eigs1[0][0], 3.83888725884306, delta=1.0e-6)
        self.assertTrue(all(s < 1.0e-6 for s in eigs1[0][1:4]))
        self.assertGreater(eigs1[0][4], 0.01)

        for lam_ref, mult in [(5.35360134118940, 4), (8.24955482, 2)]:
            with self.subTest(lam_ref=lam_ref, mult=mult):
                proc_s, out_s = run_hypermodes(
                    base_cfg
                    + f"lam0 = {lam_ref:.15f}\nlam1 = {lam_ref:.15f}\ndlam1 = 0.1\ndlam2 = 0.1\nnbi = 1\nbisec = .false.\n"
                )
                self.assertEqual(proc_s.returncode, 0, proc_s.stderr)
                sig_row = parse_float_tokens(data_lines(out_s["sig.000"])[0])[1:]
                self.assertTrue(all(s < 1.0e-6 for s in sig_row[:mult]))
                self.assertGreater(sig_row[mult], 1.0e-3)

    def test_buser_genus8_isospectral_pair(self):
        def load_geom(filename):
            lines = (REPO_ROOT / "examples" / filename).read_text().splitlines()
            return "\n".join(
                ln for ln in lines
                if ln.startswith(("genus =", "chart_mode =", "ell(", "twist(", "pants("))
            )

        geom1 = load_geom("buser_g8_s1_input.dat")
        geom2 = load_geom("buser_g8_s2_input.dat")
        tail = """
task = 1
N = 20
nb1 = 16
nr = 8
nsig = 6
sig0 = 0.05
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        proc_s1, out_s1 = run_hypermodes(
            f"{geom1}\n{tail}\nsvd_mode = 1\nlam0 = 1.5\nlam1 = 1.5\ndlam1 = 0.1\ndlam2 = 0.1\nnbi = 1\nbisec = .false.\n"
        )
        proc_s1_sp, out_s1_sp = run_hypermodes(
            f"{geom1}\n{tail}\nsvd_mode = 2\nlam0 = 1.5\nlam1 = 1.5\ndlam1 = 0.1\ndlam2 = 0.1\nnbi = 1\nbisec = .false.\n"
        )
        proc_s2, out_s2 = run_hypermodes(
            f"{geom2}\n{tail}\nsvd_mode = 2\nlam0 = 1.5\nlam1 = 1.5\ndlam1 = 0.1\ndlam2 = 0.1\nnbi = 1\nbisec = .false.\n"
        )
        self.assertEqual(proc_s1.returncode, 0, proc_s1.stderr)
        self.assertEqual(proc_s1_sp.returncode, 0, proc_s1_sp.stderr)
        self.assertEqual(proc_s2.returncode, 0, proc_s2.stderr)
        sig1 = parse_float_tokens(data_lines(out_s1["sig.000"])[0])[1:]
        sig1_sp = parse_float_tokens(data_lines(out_s1_sp["sig.000"])[0])[1:]
        sig2 = parse_float_tokens(data_lines(out_s2["sig.000"])[0])[1:]
        for a, b, c in zip(sig1, sig1_sp, sig2):
            self.assertAlmostEqual(a, b, delta=1.0e-8)
            self.assertAlmostEqual(b, c, delta=1.0e-8)

        proc_e1, out_e1 = run_hypermodes(
            f"{geom1}\n{tail}\nsvd_mode = 2\nlam0 = 0.24\nlam1 = 0.32\ndlam1 = 0.005\ndlam2 = 0.05\nnbi = 7\nbisec = .true.\n"
        )
        proc_e2, out_e2 = run_hypermodes(
            f"{geom2}\n{tail}\nsvd_mode = 2\nlam0 = 0.24\nlam1 = 0.32\ndlam1 = 0.005\ndlam2 = 0.05\nnbi = 7\nbisec = .true.\n"
        )
        self.assertEqual(proc_e1.returncode, 0, proc_e1.stderr)
        self.assertEqual(proc_e2.returncode, 0, proc_e2.stderr)
        eigs1 = [parse_float_tokens(ln) for ln in data_lines(out_e1["eig.000"])]
        eigs2 = [parse_float_tokens(ln) for ln in data_lines(out_e2["eig.000"])]
        self.assertEqual(len(eigs1), 2)
        self.assertEqual(len(eigs2), 2)
        for r1, r2, expected in zip(eigs1, eigs2, [0.27087447, 0.28524341]):
            self.assertAlmostEqual(r1[0], expected, delta=1.0e-5)
            self.assertAlmostEqual(r1[0], r2[0], delta=1.0e-7)
            self.assertLess(r1[1], 1.0e-5)
            self.assertGreater(r1[2], 1.0e-3)
            self.assertLess(r2[1], 1.0e-5)
            self.assertGreater(r2[2], 1.0e-3)

    def test_cli_input_file_argument(self):
        cfg = f"""&input
task = 1
{BOLZA_PARAMS}
N = 28
nb1 = 20
nr = 10
lam0 = 3.5
lam1 = 4.2
dlam1 = 0.005
dlam2 = 0.1
nsig = 4
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
/
"""
        with tempfile.TemporaryDirectory(prefix="hypermodes_arg_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "custom_bolza.dat").write_text(cfg)
            proc = subprocess.run(
                [str(HYPERMODES_BIN), "custom_bolza.dat"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            eigs = [parse_float_tokens(ln) for ln in data_lines((tmp / "eig.000").read_text())]
            self.assertEqual(len(eigs), 1)
            self.assertAlmostEqual(eigs[0][0], 3.83888725884306, delta=1.0e-8)

            proc_missing = subprocess.run(
                [str(HYPERMODES_BIN), "no_such_input.dat"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertNotEqual(proc_missing.returncode, 0)
            self.assertIn("Input file not found", proc_missing.stderr)

            proc_extra = subprocess.run(
                [str(HYPERMODES_BIN), "custom_bolza.dat", "extra.dat"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertNotEqual(proc_extra.returncode, 0)
            self.assertIn("at most one positional input file", proc_extra.stderr)

    def test_cli_parameter_overrides(self):
        base_cfg = f"""&input
task = 1
{BOLZA_PARAMS}
N = 20
nb1 = 15
nr = 10
lam0 = 3.0
lam1 = 10.0
dlam1 = 0.02
dlam2 = 0.1
nsig = 5
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
/
"""
        with tempfile.TemporaryDirectory(prefix="hypermodes_cli_ovr_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "input.dat").write_text(base_cfg)

            proc = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    "input.dat",
                    "--N", "30",
                    "--nb1=18",
                    "--lam0", "3.7",
                    "--lam1=4.0",
                    "--dlam1", "0.01",
                    "--nsig", "4",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("N=30  nb1=18", proc.stdout)
            self.assertIn("nsig=4", proc.stdout)
            eigs = [parse_float_tokens(ln) for ln in data_lines((tmp / "eig.000").read_text())]
            self.assertEqual(len(eigs), 1)
            self.assertAlmostEqual(eigs[0][0], 3.83888725884306, delta=1.0e-8)

            # Switch task and parameters via CLI using the discovered eig.000
            proc_t4 = subprocess.run(
                [str(HYPERMODES_BIN), "--task=4", "--N", "30", "--nb1", "18", "--nr", "10"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc_t4.returncode, 0, proc_t4.stderr)
            err_rows = [parse_float_tokens(ln) for ln in data_lines((tmp / "error_estimates").read_text())]
            self.assertEqual(len(err_rows), 1)
            self.assertTrue(all(e < 1.0e-4 for e in err_rows[0][1:4]))

            # Help flag
            proc_help = subprocess.run(
                [str(HYPERMODES_BIN), "--help"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(proc_help.returncode, 0, proc_help.stderr)
            self.assertIn("--task", proc_help.stdout)
            self.assertIn("--lam1", proc_help.stdout)
            self.assertIn("--version", proc_help.stdout)

            # Version flags
            for ver_flag in ("--version", "-V"):
                with self.subTest(ver_flag=ver_flag):
                    proc_ver = subprocess.run(
                        [str(HYPERMODES_BIN), ver_flag],
                        cwd=tmp,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertEqual(proc_ver.returncode, 0, proc_ver.stderr)
                    self.assertRegex(proc_ver.stdout.strip(), r"^hypermodes \d+\.\d+\.\d+")

            # Invalid CLI usage
            for bad_args in [
                ["--no-such-flag"],
                ["--N"],
                ["--N", "abc"],
                ["--bisec", "maybe"],
            ]:
                with self.subTest(bad_args=bad_args):
                    proc_bad = subprocess.run(
                        [str(HYPERMODES_BIN), *bad_args],
                        cwd=tmp,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertNotEqual(proc_bad.returncode, 0)
                    self.assertTrue(proc_bad.stderr.strip())

    def test_negative_invalid_pants_topology(self):
        bad_cases = [
            (
                "disconnected genus-3 theta+theta",
                """
task = 1
genus = 3
chart_mode = 1
ell(1:6) = 4.0, 4.0, 4.0, 4.0, 4.0, 4.0
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 3, 2
pants(:, 3) = 4, 5, 6
pants(:, 4) = 4, 6, 5
""",
            ),
            (
                "invalid cuff incidence count",
                """
task = 1
genus = 2
chart_mode = 1
ell(1:3) = 4.0, 4.0, 4.0
pants(:, 1) = 1, 1, 1
pants(:, 2) = 2, 3, 3
""",
            ),
            (
                "missing pants for genus 3",
                """
task = 1
genus = 3
ell(1:6) = 4.0, 4.0, 4.0, 4.0, 4.0, 4.0
""",
            ),
        ]
        for label, body in bad_cases:
            with self.subTest(label=label):
                proc, _ = run_hypermodes(body)
                self.assertNotEqual(proc.returncode, 0)
                self.assertTrue(proc.stderr.strip(), f"Expected stderr message for {label}")

    def test_headers_and_comment_skipping(self):
        proc1, out1 = run_hypermodes(
            f"""
task = 1
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
lam0 = 3.6
lam1 = 4.1
dlam1 = 0.02
dlam2 = 0.1
nsig = 4
nbi = 7
sig0 = 0.1
bisec = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        self.assertTrue(out1["sig.000"].splitlines()[0].startswith("# lambda"))
        self.assertTrue(out1["eig.000"].splitlines()[0].startswith("# lambda"))

        commented = "# header\n\n  # indented comment\n3.83888725884306  1.0e-9\n"
        proc3, out3 = run_hypermodes(
            f"""
task = 3
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
dlam1 = 0.005
nbi = 7
nsig = 4
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig.000": commented},
        )
        self.assertEqual(proc3.returncode, 0, proc3.stderr)
        self.assertTrue(out3["eig2.000"].splitlines()[0].startswith("# lambda"))
        vals3 = parse_float_tokens(data_lines(out3["eig2.000"])[0])
        self.assertAlmostEqual(vals3[0], 3.83888725884306, delta=1.0e-6)

        proc4, out4 = run_hypermodes(
            f"""
task = 4
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
nsig = 4
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": commented},
        )
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        self.assertTrue(out4["error_estimates"].splitlines()[0].startswith("# lambda"))
        self.assertEqual(len(data_lines(out4["error_estimates"])), 1)

    def test_eigenvalue_file_fallback(self):
        cfg_t4 = f"""
task = 4
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
nsig = 4
sig0 = 0.1
rtol = 1.0e-12
atol = 1.0e-12
"""
        proc_a, out_a = run_hypermodes(cfg_t4, extra_files={"eig.000": "3.83888725884306\n"})
        self.assertEqual(proc_a.returncode, 0, proc_a.stderr)
        self.assertIn("Using eigenvalue file: eig.000", proc_a.stdout)
        self.assertEqual(len(data_lines(out_a["error_estimates"])), 1)

        proc_b, out_b = run_hypermodes(
            cfg_t4,
            extra_files={"eig2.000": "3.83888725884306\n", "eig.000": "3.80\n"},
        )
        self.assertEqual(proc_b.returncode, 0, proc_b.stderr)
        self.assertIn("Using eigenvalue file: eig2.000", proc_b.stdout)
        vals_b = parse_float_tokens(data_lines(out_b["error_estimates"])[0])
        self.assertAlmostEqual(vals_b[0], 3.83888725884306, delta=1.0e-12)

        proc_c, out_c = run_hypermodes(
            f"""
task = 3
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
dlam1 = 0.002
nbi = 7
nsig = 4
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig": "3.8385\n"},
        )
        self.assertEqual(proc_c.returncode, 0, proc_c.stderr)
        self.assertIn("Using eigenvalue file: eig", proc_c.stdout)
        vals_c = parse_float_tokens(data_lines(out_c["eig2.000"])[0])
        self.assertAlmostEqual(vals_c[0], 3.83888725884306, delta=1.0e-7)

    def test_task3_auto_bracket_expansion(self):
        proc, outputs = run_hypermodes(
            f"""
task = 3
{BOLZA_PARAMS}
N = 35
nb1 = 20
nr = 10
dlam1 = 0.002
nbi = 12
nsig = 4
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
""",
            extra_files={"eig.000": "3.825\n"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("Could not refine", proc.stdout)
        vals = parse_float_tokens(data_lines(outputs["eig2.000"])[0])
        self.assertAlmostEqual(vals[0], 3.83888725884306, delta=1.0e-9)
        self.assertLess(vals[1], 1.0e-8)

    def test_genus_scaled_default_dlam1_and_summary(self):
        proc2, _ = run_hypermodes(
            f"""
task = 1
{BOLZA_PARAMS}
N = 25
nb1 = 16
nr = 8
lam0 = 3.7
lam1 = 4.0
nsig = 4
nbi = 7
sig0 = 0.1
bisec = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertNotIn("&INPUT", proc2.stdout)
        self.assertIn("hypermodes: task=1", proc2.stdout)
        self.assertIn("Weyl check:", proc2.stdout)
        self.assertIn("0.1000E-02", proc2.stdout)

        proc4, out4 = run_hypermodes(
            """
task = 1
genus = 4
chart_mode = 2
ell(1:9) = 6.367650371430214, 6.367650371430214, 6.367650371430214, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653, 4.795655030616653
twist(1:9) = 0.0, 0.0, 0.0, 0.25, 0.25, 0.25, -0.25, -0.25, -0.25
pants(:, 1) = 1, 4, 6
pants(:, 2) = 1, 7, 9
pants(:, 3) = 2, 5, 4
pants(:, 4) = 2, 8, 7
pants(:, 5) = 3, 6, 5
pants(:, 6) = 3, 9, 8
N = 20
nb1 = 18
nr = 8
lam0 = 1.85
lam1 = 1.98
nsig = 8
nbi = 7
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
"""
        )
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        self.assertNotIn("&INPUT", proc4.stdout)
        self.assertIn("hypermodes: task=1", proc4.stdout)
        self.assertIn("Weyl check:", proc4.stdout)
        sig_rows = [parse_float_tokens(ln)[0] for ln in data_lines(out4["sig.000"])]
        self.assertGreater(len(sig_rows), 2)
        self.assertLessEqual(sig_rows[1] - sig_rows[0], 0.05 / 3.0 + 1.0e-6)

    def test_error_certification_parity_and_diagnostics(self):
        cfg = "\n".join([
            "N = 35",
            "nb1 = 20",
            "nr = 10",
            "nsig = 5",
            "sig0 = 0.1",
            "rtol = 1.0e-12",
            "atol = 1.0e-12",
        ])
        eig_str = "3.83888725884306\n"
        proc2, out2 = run_hypermodes(f"task = 2\n{cfg}", extra_files={"eig": eig_str})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        proc4, out4 = run_hypermodes(f"task = 4\n{cfg}", extra_files={"eig": eig_str})
        self.assertEqual(proc4.returncode, 0, proc4.stderr)

        for label, proc, out in [("task2", proc2, out2), ("task4", proc4, out4)]:
            self.assertIn("Certification:", proc.stdout, label)
            self.assertIn("mult=3", proc.stdout, label)
            self.assertIn("gram_min=", proc.stdout, label)
            self.assertIn("fine/colloc=", proc.stdout, label)
            header = out["error_estimates"].splitlines()[0]
            for col in ("mult", "gap_ratio", "gram_min", "fine_ratio"):
                self.assertIn(col, header)

        vals2 = parse_float_tokens(data_lines(out2["error_estimates"])[0])
        vals4 = parse_float_tokens(data_lines(out4["error_estimates"])[0])
        self.assertEqual(len(vals2), 10)
        for v2, v4 in zip(vals2, vals4):
            self.assertAlmostEqual(v2, v4, delta=1.0e-12)

        # tans=.false. omits tangential equations on collocation (non-eigenvalue
        # singular values sit near ~0.026, so sig0=0.01 isolates the 3 modes);
        # Green's bound and fine-grid check remain accurate.
        cfg_notan = "\n".join([
            "task = 4",
            "tans = .false.",
            "N = 35",
            "nb1 = 20",
            "nr = 10",
            "nsig = 5",
            "sig0 = 0.01",
            "rtol = 1.0e-12",
            "atol = 1.0e-12",
        ])
        proc_notan, out_notan = run_hypermodes(cfg_notan, extra_files={"eig": eig_str})
        self.assertEqual(proc_notan.returncode, 0, proc_notan.stderr)
        vals_nt = parse_float_tokens(data_lines(out_notan["error_estimates"])[0])
        self.assertEqual(int(round(vals_nt[6])), 3)
        self.assertGreater(vals_nt[8], 0.99)
        self.assertLess(vals_nt[9], 5.0)
        self.assertTrue(all(e < 1.0e-5 for e in vals_nt[1:4]))

    def test_error_certification_nsig_saturation_warning(self):
        cfg = "\n".join([
            "task = 4",
            "N = 35",
            "nb1 = 20",
            "nr = 10",
            "nsig = 2",
            "sig0 = 0.1",
            "rtol = 1.0e-12",
            "atol = 1.0e-12",
        ])
        proc, out = run_hypermodes(cfg, extra_files={"eig": "3.83888725884306\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        vals = parse_float_tokens(data_lines(out["error_estimates"])[0])
        self.assertEqual(len(vals), 7)
        self.assertEqual(int(round(vals[3])), 2)
        self.assertIn("multiplicity may exceed nsig", proc.stderr)

    def test_error_certification_underresolved_nb1(self):
        # Under-resolved boundary quadrature (nb1=12 for N=35, still n1 >= n2)
        # leaves ripples between collocation nodes that the fine-grid check catches.
        cfg = "\n".join([
            "task = 4",
            "N = 35",
            "nb1 = 12",
            "nr = 10",
            "nsig = 5",
            "sig0 = 0.1",
            "rtol = 1.0e-12",
            "atol = 1.0e-12",
        ])
        proc, out = run_hypermodes(cfg, extra_files={"eig": "3.83888725884306\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        vals = parse_float_tokens(data_lines(out["error_estimates"])[0])
        self.assertEqual(len(vals), 10)
        self.assertGreater(vals[9], 10.0)
        self.assertIn("increase nb1", proc.stderr)

    def test_target_err_preset_and_overrides(self):
        import re

        base_cfg = f"""
task = 1
{BOLZA_PARAMS}
lam0 = 3.5
lam1 = 4.2
dlam2 = 0.1
nsig = 5
sig0 = 0.1
bisec = .true.
tans = .true.
"""
        lam_ref = 3.83888725884306
        proc_loose, out_loose = run_hypermodes(f"{base_cfg}\ntarget_err = 1.0e-6\n")
        self.assertEqual(proc_loose.returncode, 0, proc_loose.stderr)
        self.assertIn("preset: target_err=", proc_loose.stdout)
        eig_loose = parse_float_tokens(data_lines(out_loose["eig.000"])[0])[0]
        self.assertAlmostEqual(eig_loose, lam_ref, delta=1.0e-4)

        with tempfile.TemporaryDirectory(prefix="hypermodes_preset_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "input.dat").write_text(f"&input\n{base_cfg}\n/\n")
            proc_tight = subprocess.run(
                [str(HYPERMODES_BIN), "--target-err=1e-9"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc_tight.returncode, 0, proc_tight.stderr)
            self.assertIn("preset: target_err=", proc_tight.stdout)
            eig_tight = parse_float_tokens(data_lines((tmp / "eig.000").read_text())[0])[0]
            self.assertAlmostEqual(eig_tight, lam_ref, delta=1.0e-8)

            n_loose = int(re.search(r"N=(\d+)", proc_loose.stdout).group(1))
            n_tight = int(re.search(r"N=(\d+)", proc_tight.stdout).group(1))
            self.assertGreater(n_tight, n_loose)

            # Explicit namelist N and CLI nbi override preset values while keeping coupled defaults
            (tmp / "input.dat").write_text(f"&input\n{base_cfg}\ntarget_err = 1.0e-8\nN = 30\n/\n")
            proc_ovr = subprocess.run(
                [str(HYPERMODES_BIN), "--nbi", "9"],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc_ovr.returncode, 0, proc_ovr.stderr)
            self.assertIn("N=30  ", proc_ovr.stdout)
            self.assertIn("nbi=9", proc_ovr.stdout)

        for bad_val in ("0.0", "1.5"):
            with self.subTest(bad_target_err=bad_val):
                proc_bad, _ = run_hypermodes(f"{base_cfg}\ntarget_err = {bad_val}\n")
                self.assertNotEqual(proc_bad.returncode, 0)
                self.assertTrue(proc_bad.stderr.strip())

    def test_task6_one_shot_pipeline(self):
        # 1. Legacy Bolza one-shot pipeline with target_err preset
        cfg_bolza = f"""
task = 6
{BOLZA_PARAMS}
target_err = 1.0e-8
lam0 = 3.5
lam1 = 6.0
nsig = 6
sig0 = 0.1
"""
        proc_b, out_b = run_hypermodes(cfg_bolza)
        self.assertEqual(proc_b.returncode, 0, proc_b.stderr)
        for tag in ("[task6 1/3]", "[task6 2/3]", "[task6 3/3]", "Certification:"):
            self.assertIn(tag, proc_b.stdout)
        eig2_rows = [parse_float_tokens(ln) for ln in data_lines(out_b["eig2.000"])]
        self.assertEqual(len(eig2_rows), 2)
        self.assertAlmostEqual(eig2_rows[0][0], 3.83888725884221, delta=1.0e-7)
        self.assertAlmostEqual(eig2_rows[1][0], 5.35360134118907, delta=1.0e-7)
        err_rows = [parse_float_tokens(ln) for ln in data_lines(out_b["error_estimates"])]
        self.assertEqual(len(err_rows), 2)
        for row, expected_mult in zip(err_rows, (3, 4)):
            self.assertEqual(len(row), 11)
            self.assertEqual(int(round(row[7])), expected_mult)
            self.assertTrue(all(e < 1.0e-4 for e in row[1 : 1 + expected_mult]))
            self.assertGreater(row[9], 0.99)
            self.assertLess(row[10], 5.0)

        # 2. Multi-chart Klein quartic driven via CLI overrides
        klein_cfg = """&input
genus = 3
chart_mode = 2
ell(1:6) = 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033
twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 5, 4
pants(:, 3) = 2, 4, 6
pants(:, 4) = 3, 6, 5
nsig = 10
sig0 = 0.05
/
"""
        with tempfile.TemporaryDirectory(prefix="hypermodes_task6_klein_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "klein.dat").write_text(klein_cfg)
            proc_k = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    "klein.dat",
                    "--task", "6",
                    "--target-err", "1e-6",
                    "--lam0", "2.4",
                    "--lam1", "3.0",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc_k.returncode, 0, proc_k.stderr)
            eig2_k = [parse_float_tokens(ln) for ln in data_lines((tmp / "eig2.000").read_text())]
            self.assertEqual(len(eig2_k), 1)
            self.assertAlmostEqual(eig2_k[0][0], 2.6779329, delta=1.0e-4)
            err_k = [parse_float_tokens(ln) for ln in data_lines((tmp / "error_estimates").read_text())]
            self.assertEqual(len(err_k), 1)
            self.assertEqual(int(round(err_k[0][11])), 8)
            self.assertTrue(all(e < 1.0e-2 for e in err_k[0][1:9]))

        # 3. Empty interval completes cleanly with header-only outputs
        proc_empty, out_empty = run_hypermodes(
            f"task = 6\n{BOLZA_PARAMS}\ntarget_err = 1.0e-5\nlam0 = 1.0\nlam1 = 2.0\n"
        )
        self.assertEqual(proc_empty.returncode, 0, proc_empty.stderr)
        self.assertIn("No candidate eigenvalues found", proc_empty.stdout)
        self.assertIn("error_estimates", out_empty)
        self.assertEqual(len(data_lines(out_empty["error_estimates"])), 0)
        self.assertEqual(len(data_lines(out_empty["eig2.000"])), 0)

    def test_task6_close_eigenvalues_klein_36_37(self):
        with tempfile.TemporaryDirectory(prefix="hypermodes_klein_36_37_") as tmpdir:
            proc = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    str(REPO_ROOT / "examples" / "klein_quartic_input.dat"),
                    "--task", "6",
                    "--lam0", "35.5",
                    "--lam1", "38.5",
                ],
                cwd=tmpdir,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertNotIn("Warning in task4", proc.stderr)
            err_rows = [
                parse_float_tokens(ln)
                for ln in data_lines((Path(tmpdir) / "error_estimates").read_text())
            ]
            self.assertEqual(len(err_rows), 2)
            for row, expected_lam in zip(err_rows, (36.45554434, 37.42458018)):
                self.assertEqual(len(row), 17)
                self.assertAlmostEqual(row[0], expected_lam, delta=1.0e-4)
                self.assertEqual(int(round(row[13])), 8)
                self.assertGreater(row[14], 1.0e4)
                self.assertGreater(row[15], 0.85)
                self.assertLess(row[16], 5.0)
                self.assertTrue(all(e < 1.0e-2 for e in row[1:9]))

    def test_task7_spectral_zeta_pipeline_and_formats(self):
        # 1. End-to-end task=6 -> task=7 on Bolza (auto fallback to eig2.000, plus error_estimates input)
        with tempfile.TemporaryDirectory(prefix="hypermodes_task7_bolza_") as tmpdir:
            tmp = Path(tmpdir)
            proc6 = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    str(REPO_ROOT / "examples" / "bolza_input.dat"),
                    "--task", "6",
                    "--target-err", "1e-6",
                    "--lam0", "0.0",
                    "--lam1", "20.0",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(proc6.returncode, 0, proc6.stderr)

            proc7 = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    str(REPO_ROOT / "examples" / "bolza_input.dat"),
                    "--task", "7",
                    "--s0", "-2.0",
                    "--s1", "3.0",
                    "--ds", "0.5",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(proc7.returncode, 0, proc7.stderr)
            self.assertIn("Skipping s = 1.0", proc7.stdout)
            zeta_path = tmp / "zeta.dat"
            self.assertTrue(zeta_path.exists())
            zeta_text = zeta_path.read_text()
            self.assertIn("# s  zeta(s)  err_trunc  err_tail  err_hyp  t0", zeta_text)

            rows = [parse_float_tokens(ln) for ln in data_lines(zeta_text)]
            # [-2, -1.5, -1, -0.5, 0, 0.5, (skip 1.0), 1.5, 2, 2.5, 3] => 10 rows
            self.assertEqual(len(rows), 10)
            by_s = {round(r[0], 6): r for r in rows}
            self.assertNotIn(1.0, by_s)

            # Exact local invariants and zero truncation error at non-positive integers
            self.assertAlmostEqual(by_s[0.0][1], -4.0 / 3.0, delta=1.0e-12)
            self.assertEqual(by_s[0.0][2], 0.0)
            self.assertAlmostEqual(by_s[-1.0][1], -1.0 / 15.0, delta=1.0e-12)
            self.assertEqual(by_s[-1.0][2], 0.0)
            self.assertAlmostEqual(by_s[-2.0][1], -8.0 / 315.0, delta=1.0e-11)
            self.assertEqual(by_s[-2.0][2], 0.0)

            # Non-integer s: Casimir energy s = -0.5 and s = 2.0 with positive truncation errors
            r_half = by_s[-0.5]
            self.assertEqual(len(r_half), 6)
            self.assertGreater(r_half[2], 0.0)
            self.assertGreater(r_half[3], 0.0)
            self.assertGreater(r_half[4], 0.0)
            self.assertAlmostEqual(r_half[2], r_half[3] + r_half[4], delta=1.0e-7 * r_half[2])
            self.assertAlmostEqual(r_half[1], -0.6500062, delta=2.0 * r_half[2])

            r_two = by_s[2.0]
            self.assertAlmostEqual(r_two[1], 0.4630355, delta=2.0 * r_two[2])

            # Same result when reading directly from error_estimates (with explicit mult column)
            proc7_err = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    "--task", "7",
                    "--genus", "2",
                    "--ouf2", "error_estimates",
                    "--ouf6", "zeta_err.dat",
                    "--s0", "-0.5",
                    "--s1", "2.0",
                    "--ds", "2.5",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(proc7_err.returncode, 0, proc7_err.stderr)
            rows_err = [parse_float_tokens(ln) for ln in data_lines((tmp / "zeta_err.dat").read_text())]
            self.assertEqual(len(rows_err), 2)
            self.assertAlmostEqual(rows_err[0][1], r_half[1], delta=1.0e-12)
            self.assertAlmostEqual(rows_err[1][1], r_two[1], delta=1.0e-12)

        # 2. 2-column (lambda, mult) pairs file for genus=3 without pants/ell required
        with tempfile.TemporaryDirectory(prefix="hypermodes_task7_klein_") as tmpdir:
            tmp = Path(tmpdir)
            proc_k = subprocess.run(
                [
                    str(HYPERMODES_BIN),
                    "--task", "7",
                    "--genus", "3",
                    "--ouf2", str(REPO_ROOT / "examples" / "klein_quartic_eigen.dat"),
                    "--ouf6", "klein_zeta.dat",
                    "--s0", "-1.0",
                    "--s1", "3.0",
                    "--ds", "1.0",
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(proc_k.returncode, 0, proc_k.stderr)
            rows_k = [parse_float_tokens(ln) for ln in data_lines((tmp / "klein_zeta.dat").read_text())]
            self.assertEqual(len(rows_k), 4)  # -1, 0, (skip 1), 2, 3
            by_sk = {round(r[0], 6): r for r in rows_k}
            self.assertAlmostEqual(by_sk[0.0][1], -5.0 / 3.0, delta=1.0e-12)
            self.assertAlmostEqual(by_sk[-1.0][1], -2.0 / 15.0, delta=1.0e-12)
            self.assertGreater(by_sk[2.0][1], 1.4)
            self.assertLess(by_sk[2.0][1], 1.6)
            self.assertGreater(by_sk[2.0][2], 0.0)

        # 3. Namelist s_vals array and explicit zeta_t0
        proc_svals, out_svals = run_hypermodes(
            """
task = 7
genus = 2
s_vals = -0.5, 2.0, 3.0
zeta_t0 = 0.25
ouf2 = 'eig_pairs'
ouf6 = 'custom_zeta.dat'
""",
            extra_files={
                "eig_pairs": (
                    "3.83888725884306 3\n"
                    "5.35360134118940 4\n"
                    "8.24955481520689 2\n"
                    "14.7262167878228 4\n"
                    "15.0489161332720 3\n"
                    "18.6588196272474 3\n"
                )
            },
        )
        self.assertEqual(proc_svals.returncode, 0, proc_svals.stderr)
        self.assertIn("custom_zeta.dat", out_svals)
        rows_sv = [parse_float_tokens(ln) for ln in data_lines(out_svals["custom_zeta.dat"])]
        self.assertEqual([round(r[0], 6) for r in rows_sv], [-0.5, 2.0, 3.0])
        for r in rows_sv:
            self.assertAlmostEqual(r[5], 0.25, delta=1.0e-12)

    def test_task7_error_handling(self):
        cases = [
            ("task = 7\ngenus = 1\n", "genus must be >= 2"),
            ("task = 7\ngenus = 2\ns0 = 3.0\ns1 = 1.0\n", "s1 must be >= s0"),
            ("task = 7\ngenus = 2\ns0 = 0.0\ns1 = 2.0\nds = 0.0\n", "ds must be > 0"),
            ("task = 7\ngenus = 2\nzeta_t0 = -0.1\n", "zeta_t0 must be >= 0"),
            ("task = 7\ngenus = 2\ns0 = 1.0\ns1 = 1.0\nouf2 = 'eig_p'\n", "simple pole at s = 1"),
            ("task = 7\ngenus = 2\nouf2 = 'missing_eig_file'\n", "file not found"),
        ]
        for body, expected_msg in cases:
            extra = {"eig_p": "3.838887 3\n"} if "eig_p" in body else None
            proc, _ = run_hypermodes(body, extra_files=extra)
            self.assertNotEqual(proc.returncode, 0, f"Expected failure for:\n{body}")
            self.assertIn(expected_msg, proc.stderr, f"Missing '{expected_msg}' in stderr:\n{proc.stderr}")


if __name__ == "__main__":
    unittest.main()
