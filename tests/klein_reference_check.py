import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parent.parent
HYPERMODES_BIN = Path(os.environ.get("HYPERMODES_BIN", REPO_ROOT / "hypermodes"))
REF_PATH = REPO_ROOT / "examples" / "klein_quartic_eigen.dat"


def parse_float_tokens(line):
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in line.split()]


def load_reference_eigenvalues(path):
    refs = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        tokens = stripped.split()
        refs.append((float(tokens[0]), int(tokens[1])))
    return refs


def infer_multiplicity(sigs):
    ratios = [sigs[k] / max(sigs[k - 1], 1.0e-16) for k in range(1, len(sigs))]
    best_idx = max(range(len(ratios)), key=lambda k: ratios[k])
    return best_idx + 1, ratios[best_idx]


class KleinQuarticReferenceTest(unittest.TestCase):
    def test_klein_quartic_matches_reference_spectrum(self):
        if not HYPERMODES_BIN.exists():
            self.fail(f"hypermodes binary not found at {HYPERMODES_BIN}")

        refs = load_reference_eigenvalues(REF_PATH)
        self.assertEqual(len(refs), 28)
        self.assertEqual(sum(mult for _, mult in refs), 197)

        namelist = """&input
task = 1
genus = 3
chart_mode = 2
ell(1:6) = 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033, 3.93594624883033
twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 5, 4
pants(:, 3) = 2, 4, 6
pants(:, 4) = 3, 6, 5
N = 32
nb1 = 24
nr = 10
lam0 = 2.0
lam1 = 98.0
dlam1 = 0.005
dlam2 = 0.2
nsig = 12
nbi = 7
sig0 = 0.05
bisec = .true.
tans = .true.
rtol = 1.0e-12
atol = 1.0e-12
/
"""
        with tempfile.TemporaryDirectory(prefix="hypermodes_klein_") as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "input.dat").write_text(namelist)
            proc = subprocess.run(
                [str(HYPERMODES_BIN)],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            eig_file = tmp / "eig.000"
            self.assertTrue(eig_file.exists(), "Expected eig.000 output")
            computed = [
                parse_float_tokens(line)
                for line in eig_file.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")
            ]

        self.assertEqual(
            len(computed),
            len(refs),
            f"Expected {len(refs)} eigenvalues, got {len(computed)}",
        )

        total_mult = 0
        for idx, (row, (ref_lam, ref_mult)) in enumerate(zip(computed, refs), start=1):
            lam = row[0]
            sigs = row[1:]
            mult, gap_ratio = infer_multiplicity(sigs)
            total_mult += mult
            rel_err = abs(lam - ref_lam) / ref_lam

            with self.subTest(index=idx, ref_lam=ref_lam):
                self.assertEqual(mult, ref_mult, f"Multiplicity mismatch at #{idx} ({lam:.6f})")
                self.assertLess(sigs[mult - 1], 1.0e-4, f"Small singular value too large at #{idx}")
                self.assertGreaterEqual(gap_ratio, 50.0, f"Weak spectral gap at #{idx}")
                self.assertLess(rel_err, 1.5e-3, f"Relative error too large at #{idx}: {rel_err:.2e}")

        self.assertEqual(total_mult, 197)


if __name__ == "__main__":
    unittest.main()
