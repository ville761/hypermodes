#!/usr/bin/env python3
"""Estimate zeta-regularized spectral determinants det'(Delta) for closed
hyperbolic surfaces from hypermodes eigenvalue output via the Strohmaier-Uski
Selberg trace formula splitting (arXiv:1110.2150).

Pure Python 3 standard library implementation (no third-party dependencies).
"""

import argparse
import math
import sys
from pathlib import Path
from typing import List, Optional, Tuple

EULER_GAMMA = 0.5772156649015328606

# Exact 16-point Gauss-Legendre nodes and weights on [-1, 1]
_GL16 = (
    (-9.89400934991649939e-01, 2.71524594117540582e-02),
    (-9.44575023073232600e-01, 6.22535239386477757e-02),
    (-8.65631202387831755e-01, 9.51585116824928967e-02),
    (-7.55404408355002999e-01, 1.24628971255533946e-01),
    (-6.17876244402643771e-01, 1.49595988816576819e-01),
    (-4.58016777657227370e-01, 1.69156519395002564e-01),
    (-2.81603550779258915e-01, 1.82603415044923612e-01),
    (-9.50125098376374405e-02, 1.89450610455068474e-01),
    (+9.50125098376374405e-02, 1.89450610455068474e-01),
    (+2.81603550779258915e-01, 1.82603415044923612e-01),
    (+4.58016777657227370e-01, 1.69156519395002564e-01),
    (+6.17876244402643771e-01, 1.49595988816576819e-01),
    (+7.55404408355002999e-01, 1.24628971255533946e-01),
    (+8.65631202387831755e-01, 9.51585116824928967e-02),
    (+9.44575023073232600e-01, 6.22535239386477757e-02),
    (+9.89400934991649939e-01, 2.71524594117540582e-02),
)


def e1(x: float) -> float:
    """Compute the exponential integral E_1(x) = int_x^inf (e^-u / u) du for x > 0."""
    if x <= 0.0:
        raise ValueError(f"E1(x) requires x > 0, got {x}")
    if x < 1.0:
        total = -EULER_GAMMA - math.log(x)
        term = 1.0
        for n in range(1, 80):
            term *= -x / n
            delta = -term / n
            total += delta
            if abs(delta) <= 1.0e-16 * max(abs(total), 1.0):
                break
        return total
    if x > 750.0:
        return 0.0
    # Backward continued fraction:
    # E_1(x) = exp(-x) / (x + 1 - 1^2/(x + 3 - 2^2/(x + 5 - ...)))
    depth = 100 if x < 5.0 else 60
    cf = 0.0
    for k in range(depth, 0, -1):
        cf = (k * k) / (x + 2 * k + 1 - cf)
    return math.exp(-x) / (x + 1.0 - cf)


def int_r_id(t0: float, genus: int, n_panels: int = 20) -> float:
    """Compute int_0^{t0} (R_id(t) / t) dt for a closed genus-g hyperbolic surface.

    The Selberg identity heat-trace contribution splits as:
      K_id(t) = (g - 1) * (e^{-t/4}/t + 4 * int_0^inf r e^{-t(r^2+1/4)} / (e^{2*pi*r}+1) dr)
    Subtracting the t -> 0 asymptotics (g - 1)/t + (g - 1)/12 yields R_id(t).
    """
    if t0 <= 0.0:
        raise ValueError(f"t0 must be positive, got {t0}")
    if genus < 2:
        raise ValueError(f"genus must be >= 2, got {genus}")

    p1 = (
        -math.expm1(-0.25 * t0) / t0
        - 0.25
        + 0.25 * (EULER_GAMMA + math.log(0.25 * t0) + e1(0.25 * t0))
    )

    # Integral 4 * int_0^inf [r / (e^{2*pi*r} + 1)] * (gamma + ln(t0*(r^2+1/4)) + E1(t0*(r^2+1/4))) dr
    # With u = 2*pi*r, 4 * r dr = u du / pi^2. The integrand is analytic on [0, 40]
    # (alpha = r^2 + 1/4 >= 1/4 > 0) and decays as O(u e^{-u} ln u), negligible beyond u = 40.
    # Composite 16-point Gauss-Legendre quadrature across n_panels subintervals reaches ~1e-16 accuracy.
    u_max = 40.0
    panel_w = u_max / n_panels
    half_w = 0.5 * panel_w
    inv_two_pi = 1.0 / (2.0 * math.pi)
    total = 0.0
    for p in range(n_panels):
        mid = (p + 0.5) * panel_w
        for xi, wi in _GL16:
            u = mid + half_w * xi
            r = u * inv_two_pi
            alpha = r * r + 0.25
            ta = t0 * alpha
            val = EULER_GAMMA + math.log(ta) + e1(ta)
            total += wi * half_w * u * val / (math.exp(u) + 1.0)
    p2 = total / (math.pi * math.pi)

    return (genus - 1) * (p1 + p2)


def log_det_prime(
    eigs_mults: List[Tuple[float, int]], genus: int, t0: float
) -> float:
    """Compute log det'(Delta; t0) using eigenvalues <= Lambda and the identity term."""
    sum_e1 = 0.0
    for lam, mult in eigs_mults:
        if lam <= 0.0 or mult <= 0:
            continue
        sum_e1 += mult * e1(lam * t0)
    return (
        -sum_e1
        + (genus - 1) / t0
        + ((genus + 2) / 3.0) * (EULER_GAMMA + math.log(t0))
        - int_r_id(t0, genus)
    )


def weyl_tail(lam_max: float, genus: int, t0: float) -> float:
    """Leading Weyl asymptotic tail sum_{lam > lam_max} E_1(lam * t0) >= 0."""
    if lam_max <= 0.0:
        return 0.0
    x = lam_max * t0
    if x > 750.0:
        return 0.0
    return ((genus - 1) / t0) * (math.exp(-x) - x * e1(x))


def parse_float(tok: str) -> float:
    return float(tok.replace("D", "E").replace("d", "e"))


def load_hypermodes_eig(
    path: Path, sig_tol: float = 1.0e-3, gap_min: float = 20.0
) -> Tuple[List[Tuple[float, int]], List[Tuple[float, int, float, float]]]:
    """Parse hypermodes eig.000/eig2.000 file and infer multiplicities from singular values."""
    eigs_mults: List[Tuple[float, int]] = []
    diagnostics: List[Tuple[float, int, float, float]] = []

    for lineno, raw in enumerate(path.read_text().splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        vals = [parse_float(tok) for tok in line.split()]
        lam = vals[0]
        sigs = vals[1:]
        if not sigs:
            raise ValueError(f"{path}:{lineno}: no singular values on line")
        if sigs[0] >= sig_tol:
            print(
                f"Warning: {path}:{lineno}: skipping candidate lam={lam:.8f} "
                f"with sig_1={sigs[0]:.3e} >= {sig_tol:.1e}",
                file=sys.stderr,
            )
            continue

        if len(sigs) == 1:
            mult = 1
            gap = float("inf")
        else:
            ratios = [
                sigs[k] / max(sigs[k - 1], 1.0e-16) for k in range(1, len(sigs))
            ]
            best_idx = max(range(len(ratios)), key=lambda k: ratios[k])
            gap = ratios[best_idx]
            if gap >= gap_min:
                mult = best_idx + 1
            else:
                mult = max(1, sum(1 for s in sigs if s < sig_tol))
                if mult == len(sigs):
                    print(
                        f"Warning: {path}:{lineno}: all {len(sigs)} singular values "
                        f"< {sig_tol:.1e} at lam={lam:.8f} (max gap={gap:.2f}); "
                        "true multiplicity may exceed nsig",
                        file=sys.stderr,
                    )

        eigs_mults.append((lam, mult))
        diagnostics.append((lam, mult, sigs[mult - 1], gap))

    return eigs_mults, diagnostics


def load_pairs_file(path: Path) -> List[Tuple[float, int]]:
    """Parse 2-column (lambda, multiplicity) spectral file."""
    eigs_mults: List[Tuple[float, int]] = []
    for lineno, raw in enumerate(path.read_text().splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            raise ValueError(f"{path}:{lineno}: expected '<lambda> <multiplicity>'")
        lam = parse_float(parts[0])
        mult = int(parts[1])
        if lam > 0.0 and mult > 0:
            eigs_mults.append((lam, mult))
    return eigs_mults


def find_plateau_t0(
    eigs_mults: List[Tuple[float, int]],
    genus: int,
    t0_min: float,
    t0_max: float,
    n_grid: int = 81,
    lam_max: Optional[float] = None,
    tail_correct: bool = False,
) -> Tuple[float, float, float, float]:
    """Select t0* minimizing |d(log det)/dt0| over [t0_min, t0_max]."""
    if n_grid < 3:
        raise ValueError("n_grid must be >= 3")
    t_vals = [
        t0_min + (t0_max - t0_min) * i / (n_grid - 1) for i in range(n_grid)
    ]
    ld_vals = []
    for t0 in t_vals:
        ld = log_det_prime(eigs_mults, genus, t0)
        if tail_correct and lam_max is not None:
            ld -= weyl_tail(lam_max, genus, t0)
        ld_vals.append(ld)

    best_idx = 1
    best_deriv = float("inf")
    for i in range(1, n_grid - 1):
        dt = t_vals[i + 1] - t_vals[i - 1]
        deriv = abs(ld_vals[i + 1] - ld_vals[i - 1]) / dt
        if deriv < best_deriv:
            best_deriv = deriv
            best_idx = i

    t0_star = t_vals[best_idx]
    ld_star = ld_vals[best_idx]
    return t0_star, ld_star, math.exp(ld_star), best_deriv


def format_exp(val: float) -> str:
    return f"{val:.3e}"


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Estimate spectral determinant det'(Delta) from hypermodes output."
    )
    parser.add_argument("eig_file", type=Path, help="Path to eig.000/eig2.000 or pairs file")
    parser.add_argument("--genus", type=int, required=True, help="Genus g >= 2 of the surface")
    parser.add_argument(
        "--format",
        choices=("eig", "pairs"),
        default="eig",
        help="Input format: hypermodes eig file ('eig') or 2-column lambda/mult ('pairs')",
    )
    parser.add_argument(
        "--sig-tol",
        type=float,
        default=1.0e-3,
        help="Singular-value cutoff for valid eigenvalues in 'eig' format (default: 1e-3)",
    )
    parser.add_argument(
        "--gap-min",
        type=float,
        default=20.0,
        help="Minimum singular-value gap ratio sig_{m+1}/sig_m for multiplicity inference",
    )
    parser.add_argument(
        "--t0",
        type=float,
        default=None,
        help="Explicit Selberg splitting parameter t0 (omit for automatic plateau search)",
    )
    parser.add_argument(
        "--t0-min",
        type=float,
        default=0.05,
        help="Lower bound for plateau search (default: 0.05)",
    )
    parser.add_argument(
        "--t0-max",
        type=float,
        default=0.45,
        help="Upper bound for plateau search (default: 0.45)",
    )
    parser.add_argument(
        "--sweep",
        action="store_true",
        help="Print a t0 stability table across [t0-min, t0-max]",
    )
    parser.add_argument(
        "--tail-correct",
        action="store_true",
        help="Subtract asymptotic Weyl tail above lam_max when evaluating log det'(Delta)",
    )
    parser.add_argument(
        "--systole",
        type=float,
        default=None,
        help="Optional systole length L to report hyperbolic bound exp(-L^2/(4*t0))",
    )
    args = parser.parse_args()

    if args.genus < 2:
        parser.error("--genus must be >= 2")

    if args.format == "eig":
        eigs_mults, diags = load_hypermodes_eig(
            args.eig_file, sig_tol=args.sig_tol, gap_min=args.gap_min
        )
    else:
        eigs_mults = load_pairs_file(args.eig_file)
        diags = []

    if not eigs_mults:
        print("Error: no valid positive eigenvalues found.", file=sys.stderr)
        return 1

    eigs_mults.sort(key=lambda pair: pair[0])
    lam_min = eigs_mults[0][0]
    lam_max = eigs_mults[-1][0]
    n_distinct = len(eigs_mults)
    n_total = sum(m for _, m in eigs_mults)

    print(
        f"Loaded {n_distinct} distinct eigenvalues ({n_total} modes) from {args.eig_file} "
        f"(genus={args.genus}, lam in [{lam_min:.6f}, {lam_max:.6f}])"
    )
    if diags:
        max_cluster_sig = max(d[2] for d in diags)
        finite_gaps = [d[3] for d in diags if math.isfinite(d[3])]
        min_gap = min(finite_gaps) if finite_gaps else float("inf")
        print(
            f"Multiplicity inference: max cluster sig_m={max_cluster_sig:.3e}, "
            f"min gap ratio={min_gap:.2e}"
        )

    if args.t0 is not None:
        t0_eval = args.t0
        ld_raw = log_det_prime(eigs_mults, args.genus, t0_eval)
        tail = weyl_tail(lam_max, args.genus, t0_eval)
        ld = ld_raw - tail if args.tail_correct else ld_raw
        det_val = math.exp(ld)
        print(f"\nEvaluation at explicit t0 = {t0_eval:.6f}:")
        print(f"  log det'(Delta) = {ld:.12f}")
        print(f"  det'(Delta)     = {det_val:.12f}")
        print(f"  weyl_tail       = {format_exp(tail)} (exp(-lam_max*t0) = {format_exp(math.exp(-lam_max * t0_eval))})")
        if args.systole is not None:
            hyp_scale = math.exp(-(args.systole ** 2) / (4.0 * t0_eval))
            print(f"  systole scale   = {format_exp(hyp_scale)} (L={args.systole:.6f})")
    else:
        t0_star, ld_star, det_star, slope = find_plateau_t0(
            eigs_mults,
            args.genus,
            args.t0_min,
            args.t0_max,
            lam_max=lam_max,
            tail_correct=args.tail_correct,
        )
        tail = weyl_tail(lam_max, args.genus, t0_star)
        mode_str = "tail-corrected" if args.tail_correct else "uncorrected"
        print(
            f"\nAutomatic plateau estimate ({mode_str}) in [{args.t0_min}, {args.t0_max}]:"
        )
        print(f"  t0*             = {t0_star:.6f} (|d log det / dt0| = {slope:.3e})")
        print(f"  log det'(Delta) = {ld_star:.12f}")
        print(f"  det'(Delta)     = {det_star:.12f}")
        print(
            f"  weyl_tail       = {format_exp(tail)} "
            f"(exp(-lam_max*t0*) = {format_exp(math.exp(-lam_max * t0_star))})"
        )
        if args.systole is not None:
            hyp_scale = math.exp(-(args.systole ** 2) / (4.0 * t0_star))
            print(f"  systole scale   = {format_exp(hyp_scale)} (L={args.systole:.6f})")

    if args.sweep:
        print("\nStability sweep across t0:")
        header = "  t0        det'(Delta)       log det'(Delta)    weyl_tail   exp(-lam_max*t0)"
        if args.systole is not None:
            header += "   exp(-L^2/(4*t0))"
        print(header)
        n_pts = 9
        for i in range(n_pts):
            t0 = args.t0_min + (args.t0_max - args.t0_min) * i / (n_pts - 1)
            ld_raw = log_det_prime(eigs_mults, args.genus, t0)
            tail = weyl_tail(lam_max, args.genus, t0)
            ld = ld_raw - tail if args.tail_correct else ld_raw
            row = (
                f"  {t0:6.3f}    {math.exp(ld):14.10f}    {ld:15.10f}"
                f"    {tail:9.3e}   {math.exp(-lam_max * t0):10.3e}"
            )
            if args.systole is not None:
                row += f"       {math.exp(-(args.systole ** 2) / (4.0 * t0)):10.3e}"
            print(row)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
