import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parent.parent
HYPERMODES_BIN = Path(os.environ.get("HYPERMODES_BIN", REPO_ROOT / "hypermodes"))
BOLZA_REF_FILE = REPO_ROOT / "examples" / "bolza_eigen.dat"

BOLZA_INPUT = """&input
task = 1
ell1 = 4.8969048953561515800106198272717
ell2 = 3.0571418389619963225449123695873
ell3 = 3.0571418389619963225449123695873
t1 = 0.5
t2 = 0.0
t3 = 0.0
N = 50
nb1 = 30
nr = 10
lam0 = 0.0
lam1 = 102.0
dlam1 = 0.001
dlam2 = 0.15
nsig = 6
nbi = 7
sig0 = 0.1
bisec = .true.
tans = .true.
rtol = 1.0e-13
atol = 1.0e-13
/
"""


def parse_float_tokens(line):
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in line.split()]


def load_reference_spectrum(path):
    entries = []
    for raw_line in path.read_text().splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        entries.append((float(parts[0]), int(parts[1])))
    return entries


class BolzaReferenceTests(unittest.TestCase):
    def test_bolza_eigenvalues_and_multiplicities(self):
        self.assertTrue(
            HYPERMODES_BIN.exists(),
            f"hypermodes binary not found at {HYPERMODES_BIN}",
        )
        self.assertTrue(
            BOLZA_REF_FILE.exists(),
            f"Bolza reference file not found at {BOLZA_REF_FILE}",
        )

        expected = load_reference_spectrum(BOLZA_REF_FILE)
        self.assertEqual(len(expected), 33)
        self.assertEqual(sum(mult for _, mult in expected), 99)

        with tempfile.TemporaryDirectory(prefix="hypermodes_bolza_ref_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "input.dat").write_text(BOLZA_INPUT)
            proc = subprocess.run(
                [str(HYPERMODES_BIN)],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            eig_path = tmp / "eig.000"
            self.assertTrue(eig_path.exists(), "eig.000 was not generated")
            eig_text = eig_path.read_text()
            self.assertTrue(eig_text.strip(), "eig.000 was empty")

        found = []
        for raw_line in eig_text.splitlines():
            stripped = raw_line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            vals = parse_float_tokens(stripped)
            found.append((vals[0], vals[1:]))

        self.assertEqual(
            len(found),
            len(expected),
            f"Expected {len(expected)} distinct eigenvalues in [0, 102], found {len(found)}",
        )

        for k, ((lam_ref, mult_ref), (lam_hm, sigs)) in enumerate(zip(expected, found), start=1):
            self.assertGreaterEqual(mult_ref, 1)
            self.assertLess(
                mult_ref,
                len(sigs),
                f"Eigenvalue #{k} ({lam_hm:.10f}): nsig={len(sigs)} too small for mult={mult_ref}",
            )

            for j, sig in enumerate(sigs[:mult_ref], start=1):
                self.assertLess(
                    sig,
                    1.0e-9,
                    f"Eigenvalue #{k} (lam={lam_hm:.10f}, ref={lam_ref}): "
                    f"singular value #{j} = {sig:.3e} expected < 1e-9 (sigs={sigs})",
                )
            self.assertGreater(
                sigs[mult_ref],
                1.0e-3,
                f"Eigenvalue #{k} (lam={lam_hm:.10f}, ref={lam_ref}): "
                f"non-null singular value #{mult_ref + 1} = {sigs[mult_ref]:.3e} expected > 1e-3 (sigs={sigs})",
            )

            mult_hm = sum(1 for s in sigs if s < 1.0e-6)
            self.assertEqual(
                mult_hm,
                mult_ref,
                f"Multiplicity mismatch at eigenvalue #{k} (lam={lam_hm:.10f}, ref={lam_ref}): "
                f"computed {mult_hm}, expected {mult_ref}, sigs={sigs}",
            )

            rel_err = abs(lam_hm - lam_ref) / lam_hm
            self.assertLess(
                rel_err,
                1.5e-3,
                f"Eigenvalue #{k} relative discrepancy {rel_err:.3e} >= 1.5e-3 against "
                f"Joseph (2021) FEM reference (computed={lam_hm:.10f}, ref={lam_ref})",
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
