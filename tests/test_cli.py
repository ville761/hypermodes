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

        eig_lines = [ln for ln in outputs["eig.000"].splitlines() if ln.strip()]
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
        vals = parse_float_tokens(outputs["eig2.000"].splitlines()[0])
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
        vals = parse_float_tokens(outputs["error_estimates"].splitlines()[0])
        errs = vals[1:]
        self.assertEqual(len(errs), 5)
        for e in errs[:3]:
            self.assertLess(e, 1.0e-5)
        for e in errs[3:]:
            self.assertGreater(e, 1.0)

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
        sig_lines = [ln for ln in outputs["sig.000"].splitlines() if ln.strip()]
        self.assertTrue(sig_lines)
        for ln in sig_lines:
            vals = parse_float_tokens(ln)
            self.assertTrue(all(math.isfinite(x) and x >= 0.0 for x in vals))
        eig_lines = [ln for ln in outputs["eig.000"].splitlines() if ln.strip()]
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
        err_vals = parse_float_tokens(out4["error_estimates"].splitlines()[0])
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


if __name__ == "__main__":
    unittest.main()
