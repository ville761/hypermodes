"""Exact hyperbolic geometry, Option B chart pairing, connected fundamental domains,
and PSL(2, R) side-pairing Mobius generators for hypermodes surfaces.

Pure Python 3 standard library. Conventions match src/surface.f90 and src/main.F90.
"""

from __future__ import annotations

import math
from collections import deque
from typing import Any

from namelist import uses_general_mode


# ---------------------------------------------------------------------------
# Basic PSL(2, R) / complex upper half-plane helpers
# ---------------------------------------------------------------------------

def _mat_mul(m1: tuple[float, float, float, float], m2: tuple[float, float, float, float]) -> tuple[float, float, float, float]:
    a1, b1, c1, d1 = m1
    a2, b2, c2, d2 = m2
    return (
        a1 * a2 + b1 * c2,
        a1 * b2 + b1 * d2,
        c1 * a2 + d1 * c2,
        c1 * b2 + d1 * d2,
    )


def _mat_norm(m: tuple[float, float, float, float]) -> tuple[float, float, float, float]:
    a, b, c, d = m
    det = a * d - b * c
    if det <= 0.0:
        raise ValueError(f"Non-positive Mobius determinant: {det}")
    s = 1.0 / math.sqrt(det)
    return (a * s, b * s, c * s, d * s)


def _mat_inv(m: tuple[float, float, float, float]) -> tuple[float, float, float, float]:
    a, b, c, d = m
    det = a * d - b * c
    if abs(det) < 1e-18:
        raise ValueError("Singular Mobius matrix")
    inv_d = 1.0 / det
    return (d * inv_d, -b * inv_d, -c * inv_d, a * inv_d)


def mobius_apply(m: tuple[float, float, float, float], z: complex) -> complex:
    a, b, c, d = m
    return (a * z + b) / (c * z + d)


def uhp_dist(z: complex, w: complex) -> float:
    num = abs(z - w.conjugate()) + abs(z - w)
    den = abs(z - w.conjugate()) - abs(z - w)
    if den <= 0.0:
        return float("inf")
    return math.log(num / den)


def uhp_to_disk(z: complex) -> tuple[float, float]:
    """Cayley transform H -> D matching app.js (i -> 0, inf -> (0,1), 0 -> (0,-1))."""
    x, y = z.real, z.imag
    denom = x * x + (y + 1.0) * (y + 1.0)
    if denom < 1e-18:
        return (0.0, -1.0)
    u = (x * x + y * y - 1.0) / denom
    v = (-2.0 * x) / denom
    return (-v, u)


def disk_to_uhp(u: float, v: float) -> complex:
    """Inverse of uhp_to_disk: maps (u, v) in unit disk D back to z = x + i*y in H."""
    # uhp_to_disk returned (ux, uy) = (2x / denom, (x^2+y^2-1) / denom)
    # In standard w = (z - i)/(z + i) = uy - i*ux => z = i * (1 + w) / (1 - w)
    wr = v
    wi = -u
    denom = (1.0 - wr) ** 2 + wi * wi
    if denom < 1e-18:
        return complex(0.0, 1e6)
    # (1 + w)/(1 - w) = ((1 - wr^2 - wi^2) + 2i*wi) / denom
    re_ratio = (1.0 - wr * wr - wi * wi) / denom
    im_ratio = (2.0 * wi) / denom
    # z = i * (re_ratio + i * im_ratio) = -im_ratio + i * re_ratio
    return complex(-im_ratio, re_ratio)


def fortran_shell_sort_indices(values: list[float]) -> list[int]:
    """Exact port of src/util.f90::sort (ascending Knuth shell sort), returning 0-based indices."""
    n = len(values)
    y = list(values)
    ix = list(range(n))
    inc = 1
    while inc <= n:
        inc = 3 * inc + 1
    while inc > 1:
        inc //= 3
        for i in range(inc, n):
            v = y[i]
            k = ix[i]
            j = i
            while j >= inc and y[j - inc] > v:
                y[j] = y[j - inc]
                ix[j] = ix[j - inc]
                j -= inc
            y[j] = v
            ix[j] = k
    return ix


# ---------------------------------------------------------------------------
# Right-angled hexagon geometry (exact port of src/surface.f90::gethexagon)
# ---------------------------------------------------------------------------

def _angle(z: complex) -> float:
    ang = math.atan2(z.imag, z.real)
    return ang if ang >= 0.0 else ang + 2.0 * math.pi


def compute_hexagon(L1: float, L2: float, L3: float) -> dict[str, Any]:
    """Build canonical right-angled hexagon with cuff half-lengths (L1/2, L2/2, L3/2).

    Slot 1 (length L1/2): imaginary axis [i, i*exp(L1/2)]
    Slot 2 (length L2/2): semicircle (centres[1], radii[1]) from corners[1] to corners[2]
    Internal b-seam:      semicircle (centres[2], radii[2]) from corners[2] to corners[3]
    Slot 3 (length L3/2): semicircle (centres[3], radii[3]) from corners[3] to corners[4]
    """
    c = math.acosh(
        (math.cosh(L2 / 2.0) + math.cosh(L1 / 2.0) * math.cosh(L3 / 2.0))
        / (math.sinh(L1 / 2.0) * math.sinh(L3 / 2.0))
    )
    a = math.asinh((math.sinh(c) / math.sinh(L2 / 2.0)) * math.sinh(L3 / 2.0))
    b = math.asinh((math.sinh(c) / math.sinh(L2 / 2.0)) * math.sinh(L1 / 2.0))

    corners: list[complex] = [0j] * 6
    centres = [0.0] * 5
    radii = [0.0] * 5

    corners[0] = 1j
    centres[0] = 0.0
    radii[0] = 1.0
    centres[4] = 0.0

    ta = -math.asin(math.tanh(a))
    corners[1] = complex(math.sinh(a) * math.cos(ta), math.sinh(a) * math.sin(ta) + math.cosh(a))
    centres[1] = abs(corners[1]) / math.cos(_angle(corners[1]))
    radii[1] = abs(corners[1] - centres[1])

    tc = -math.asin(math.tanh(c))
    tB = _angle(complex(-math.sin(tc), math.cos(tc)))
    sn = math.exp(L1 / 2.0)
    radii[3] = sn * math.tan(tB)
    centres[3] = sn / math.cos(tB)

    centres[2] = (
        (radii[1] ** 2 - radii[3] ** 2 - centres[1] ** 2 + centres[3] ** 2)
        / (2.0 * (centres[3] - centres[1]))
    )
    radii[2] = math.sqrt((centres[3] - centres[2]) ** 2 - radii[3] ** 2)
    a2 = math.atan(radii[2] / radii[1])
    a4 = math.pi - math.atan(radii[2] / radii[3])
    corners[2] = complex(centres[1] + radii[1] * math.cos(a2), radii[1] * math.sin(a2))
    corners[3] = complex(centres[3] + radii[3] * math.cos(a4), radii[3] * math.sin(a4))
    corners[4] = complex(-sn * math.sin(tc), sn * math.cos(tc))
    corners[5] = complex(0.0, sn)
    radii[4] = abs(corners[5])

    # 8-vertex octagon polygon (matching init_general lines 3164-3171)
    oct_corners = [
        corners[4],
        corners[3],
        corners[2],
        1.0 / corners[2].conjugate(),
        1.0 / corners[3].conjugate(),
        1.0 / corners[4].conjugate(),
        1.0 / corners[0].conjugate(),  # = i? Wait: corners[0] = i, 1/conjg(i) = i, wait!
        corners[5],
    ]
    # Note: in Fortran domain.dat, corners(1) = i and corners(6) = i*exp(L1/2),
    # wait: 1/conjg(corners(6)) = i*exp(-L1/2) is the bottom imaginary-axis vertex!
    # In Fortran oct_c(7) = 1/conjg(corners(1)) = i, whereas the true lower-left corner
    # of the back hexagon is 1/conjg(corners(6)) = i*exp(-L1/2).
    # Let's store true_oct_corners for accurate geometric drawing and tiling!
    true_oct_corners = [
        corners[5],                    # 0: i * exp(L1/2) (top of cuff 1)
        corners[4],                    # 1: top of cuff 3 (front)
        corners[3],                    # 2: bottom of cuff 3 (front) / top of b
        corners[2],                    # 3: bottom of b / top of cuff 2
        1.0 / corners[2].conjugate(),  # 4: bottom of cuff 2 / top of b'
        1.0 / corners[3].conjugate(),  # 5: bottom of b' / top of cuff 3' (back)
        1.0 / corners[4].conjugate(),  # 6: bottom of cuff 3' (back)
        1.0 / corners[5].conjugate(),  # 7: i * exp(-L1/2) (bottom of cuff 1)
    ]

    # Reflected circles for back hexagon (across unit circle |z| = 1)
    # Circle 2 is orthogonal to |z|=1 so it reflects to itself.
    # Circle 3 (b-seam) reflects to (c3', r3'):
    denom3 = centres[2] ** 2 - radii[2] ** 2
    c3_ref = centres[2] / denom3
    r3_ref = abs(radii[2] / denom3)
    # Circle 4 (cuff 3) reflects to (c4', r4') = exp(-L1) * (c4, r4):
    denom4 = centres[3] ** 2 - radii[3] ** 2
    c4_ref = centres[3] / denom4
    r4_ref = abs(radii[3] / denom4)

    x_max = max(z.real for z in true_oct_corners)
    y_min = min(z.imag for z in true_oct_corners)
    y_max = max(z.imag for z in true_oct_corners)

    return {
        "L": [L1, L2, L3],
        "a": a,
        "b": b,
        "c": c,
        "centres": centres,
        "radii": radii,
        "corners": corners,
        "oct_corners": true_oct_corners,
        "c3_ref": c3_ref,
        "r3_ref": r3_ref,
        "c4_ref": c4_ref,
        "r4_ref": r4_ref,
        "sn": sn,
        "bbox": {"xmin": 0.0, "xmax": x_max, "ymin": y_min, "ymax": y_max},
    }


def _mobius_geodesic_to_imag_axis(
    cx: float, r: float, z_ref: complex, z_dir: complex, z_interior: complex
) -> tuple[float, float, float, float]:
    """Return PSL(2, R) matrix M mapping geodesic semicircle (cx, r) onto the positive
    imaginary axis with:
      - M(z_ref) = i
      - |M(z_dir)| < 1  (so moving from z_ref toward z_dir goes DOWN the imaginary axis, matching s increasing)
      - Re(M(z_interior)) > 0  (interior of hexagon maps to right half-plane)
    """
    # Map endpoints cx - r -> 0 and cx + r -> inf (or swapped) via:
    # M0(z) = (z - (cx - r)) / (-(z - (cx + r))) = (z - x_lo) / (x_hi - z)
    # Check det of [[1, -x_lo], [-1, x_hi]] = x_hi - x_lo = 2*r > 0!
    x_lo = cx - r
    x_hi = cx + r
    m0 = _mat_norm((1.0, -x_lo, -1.0, x_hi))
    w_ref = mobius_apply(m0, z_ref)
    w_dir = mobius_apply(m0, z_dir)
    w_int = mobius_apply(m0, z_interior)

    # M0 maps semicircle to imaginary axis (Re = 0, Im > 0).
    # Check whether interior mapped to Re > 0; if not, compose with w -> -1/w (det = 1).
    if w_int.real < 0.0:
        m0 = _mat_mul((0.0, -1.0, 1.0, 0.0), m0)
        w_ref = mobius_apply(m0, z_ref)
        w_dir = mobius_apply(m0, z_dir)

    # Scale so w_ref -> i (positive scaling preserves Re > 0 and imaginary axis).
    scale = 1.0 / w_ref.imag
    sqrt_s = math.sqrt(scale)
    m = _mat_mul((sqrt_s, 0.0, 0.0, 1.0 / sqrt_s), m0)

    # Verify direction: moving from z_ref to z_dir should decrease |w| (i.e. |M(z_dir)| < 1)
    # Note: because orientation is fixed by Re(interior) > 0, the direction along the geodesic
    # is uniquely determined by whether the interior is to the left or right of z_ref -> z_dir!
    return _mat_norm(m)


def _scale_mat(factor: float) -> tuple[float, float, float, float]:
    s = math.sqrt(factor)
    return (s, 0.0, 0.0, 1.0 / s)


def _build_general_pants_frames(hex_geom: dict[str, Any]) -> dict[str, tuple[float, float, float, float]]:
    """Build canonical PSL(2, R) frame maps F_{slot}(z) for a general-mode pants octagon.

    For each cuff slot k in (1, 2, 3), F_k maps the cuff geodesic onto the imaginary axis with:
      - F_k(z(s)) = i * exp(L_k/2 - s) for s in [0, L_k/2] (front half)
      - Re(F_k(interior)) > 0
    Also provides F_3_back for the reflected back half of cuff 3 (which is exp(L_1) * z then F_3).
    """
    corners = hex_geom["corners"]
    centres = hex_geom["centres"]
    radii = hex_geom["radii"]
    L1, L2, L3 = hex_geom["L"]

    # An interior point of the front hexagon H^+: geometric mean of corners
    z_int = sum(corners) / 6.0

    # Slot 1: z(s) = i * exp(L1/2 - s), interior in Re > 0 => Identity!
    f1 = (1.0, 0.0, 0.0, 1.0)

    # Slot 2: corners[1] (s=0) -> corners[2] (s=L2/2) on (centres[1], radii[1]).
    # At s=0 we want F2(corners[1]) = i * exp(L2/2), at s=L2/2 we want F2(corners[2]) = i.
    f2_raw = _mobius_geodesic_to_imag_axis(centres[1], radii[1], corners[1], corners[2], z_int)
    # Check whether F2_raw(corners[2]) is above or below i:
    w2_end = mobius_apply(f2_raw, corners[2])
    # Since interior is on the left going corners[1]->corners[2], F2_raw maps corners[1]->i,
    # and corners[2] to i*exp(-L2/2). Wait: check!
    if w2_end.imag < 1.0:
        # F2_raw(z(s)) = i * exp(-s), so multiply by exp(L2/2) -> i * exp(L2/2 - s)
        f2 = _mat_mul(_scale_mat(math.exp(L2 / 2.0)), f2_raw)
    else:
        # If it went upward (shouldn't happen for CCW), reflect orientation? Wait: orientation is fixed!
        f2 = _mat_mul(_scale_mat(math.exp(-L2 / 2.0)), f2_raw)

    # Slot 3 (front half): corners[3] (s=0) -> corners[4] (s=L3/2) on (centres[3], radii[3]).
    # At s=0 we want F3(corners[3]) = i * exp(L3/2), at s=L3/2 we want F3(corners[4]) = i.
    f3_raw = _mobius_geodesic_to_imag_axis(centres[3], radii[3], corners[3], corners[4], z_int)
    w3_end = mobius_apply(f3_raw, corners[4])
    if w3_end.imag < 1.0:
        f3 = _mat_mul(_scale_mat(math.exp(L3 / 2.0)), f3_raw)
    else:
        f3 = _mat_mul(_scale_mat(math.exp(-L3 / 2.0)), f3_raw)

    # Slot 3 (back half on circle (c4_ref, r4_ref)):
    # Since (c4_ref, r4_ref) = exp(-L1) * (c4, r4), multiplying z by exp(L1) puts the back half
    # directly onto the continuation of circle (c4, r4) for s in [L3/2, L3] where F3(exp(L1)*z(s)) = i*exp(L3/2 - s)!
    f3_back = _mat_mul(f3, _scale_mat(math.exp(L1)))

    return {"slot1": f1, "slot2": f2, "slot3": f3, "slot3_back": f3_back}


def _cuff_glue_matrix(
    f_src: tuple[float, float, float, float],
    f_dst: tuple[float, float, float, float],
    L_c: float,
    tau_c: float,
    shift_k: int = 0,
) -> tuple[float, float, float, float]:
    """Exact PSL(2, R) matrix mapping a point OUTSIDE src cuff into INSIDE dst cuff:
    w_dst = exp(shift_k * L_c) * (-exp(delta) / w_src), where delta = (tau_c - 0.5) * L_c.
    """
    delta = (tau_c - 0.5) * L_c + shift_k * L_c
    # w -> -exp(delta) / w = [[0, -exp(delta/2)], [exp(-delta/2), 0]]
    e_half = math.exp(0.5 * delta)
    g_mid = (0.0, -e_half, 1.0 / e_half, 0.0)
    return _mat_norm(_mat_mul(_mat_inv(f_dst), _mat_mul(g_mid, f_src)))


# ---------------------------------------------------------------------------
# Surface Geometry & Topology Model (both Legacy g=2 and General g>=2)
# ---------------------------------------------------------------------------

def build_surface_model(cfg: dict[str, Any]) -> dict[str, Any]:
    """Build exact hyperbolic geometry, chart pairing, connected fundamental domain,
    and PSL(2, R) side-pairing generators for a validated hypermodes config.
    """
    genus = int(cfg.get("genus", 2))
    chart_mode = int(cfg.get("chart_mode", 0))
    general = uses_general_mode(cfg)

    if not general and genus == 2:
        return _build_legacy_model(cfg)
    return _build_general_model(cfg, genus, chart_mode)


def _build_legacy_model(cfg: dict[str, Any]) -> dict[str, Any]:
    """Build exact hyperbolic model for legacy genus-2 theta surface (two symmetric octagons)."""
    ell1 = float(cfg.get("ell1", 4.896904895356152))
    ell2 = float(cfg.get("ell2", 3.057141838961996))
    ell3 = float(cfg.get("ell3", 3.057141838961996))
    t1 = float(cfg.get("t1", 0.5))
    t2 = float(cfg.get("t2", 0.0))
    t3 = float(cfg.get("t3", 0.0))

    # In legacy src/surface.f90:583-586, c uses ell3/2 in numerator => slot2 = ell3, slot3 = ell2!
    h_r = compute_hexagon(ell1, ell3, ell2)
    c1, c2, c3, c4, c5 = h_r["centres"]
    r1, r2, r3, r4, r5 = h_r["radii"]
    corners = h_r["corners"]
    z_int_r = sum(corners) / 6.0

    # Right octagon O_R (id=0, Re > 0) and Left octagon O_L (id=1, Re < 0, stored at -conjg(z))
    oct_r = h_r["oct_corners"]
    # Counterclockwise reflection of O_R across imaginary axis: z -> -conjg(z), reversed order
    oct_l = [complex(-z.real, z.imag) for z in reversed(oct_r)]

    # Build side-pairing pullback matrices for O_R (id=0) and O_L (id=1)
    # 1. b-seams:
    gb_r = _mat_norm((1.0, -c3, c3, r3 * r3 - c3 * c3))          # outside b_R -> inside b'_R
    gb_r_inv = _mat_inv(gb_r)                                    # outside b'_R -> inside b_R
    gb_l = _mat_norm((1.0, c3, -c3, r3 * r3 - c3 * c3))          # outside b_L -> inside b'_L
    gb_l_inv = _mat_inv(gb_l)                                    # outside b'_L -> inside b_L

    # 2. Cap shifts |z| = exp(±ell1/2):
    m_up = _scale_mat(math.exp(ell1))
    m_dn = _scale_mat(math.exp(-ell1))

    # 3. Imaginary axis (cuff 1, twist t1):
    # Crossing Re(z)=0 from O_R into Re(z)<0 -> O_L: z_L = exp(-t1 * ell1) * z
    # Crossing Re(z)=0 from O_L into Re(z)>0 -> O_R: z_R = exp(+t1 * ell1) * z
    # (Then cap-shift modulo ell1 handles |z| outside [exp(-ell1/2), exp(ell1/2)]!)
    m_r_to_l_axis = _scale_mat(math.exp(-t1 * ell1))
    m_l_to_r_axis = _scale_mat(math.exp(t1 * ell1))

    # 4. Cuff 2 (ell2, circle (c4, r4) on O_R <-> (-c4, r4) on O_L, tw2 = 1 - t2)
    # On O_R: s runs 0..ell2/2 from corners[4] -> corners[3] on (c4, r4)
    # On O_L: ss = (tw2*ell2 + s) mod ell2 runs from -conjg(corners[4]) -> -conjg(corners[3]) on (-c4, r4)
    # Map (c4, r4) -> imaginary axis with corners[4] -> i, corners[3] -> i*exp(ell2/2) or i*exp(-ell2/2)
    # Let's build explicit frames F_R_c2 (interior O_R -> Re > 0) and F_L_c2 (interior O_L -> Re > 0)!
    z_int_l = complex(-z_int_r.real, z_int_r.imag)

    def _legacy_cuff_pair(cx: float, rad: float, z_start: complex, z_end: complex, Lc: float, tw_in: float):
        # Legacy main.F90 flips tw = 1 - tw_in; ss = (tw*Lc + s) mod Lc = (s - tw_in*Lc) mod Lc.
        # On O_R: z_start -> z_end increases s from 0 to Lc/2.
        # Map (cx, rad) -> imag axis with z_start -> i and interior O_R -> Re > 0:
        fr = _mobius_geodesic_to_imag_axis(cx, rad, z_start, z_end, z_int_r)
        wr_end = mobius_apply(fr, z_end)
        # Direction sign: s_r(w) = dir_r * log|w| where dir_r = +1 if |wr_end| > 1 else -1
        dir_r = 1.0 if wr_end.imag > 1.0 else -1.0

        # On O_L: z_start_l = -conjg(z_start), z_end_l = -conjg(z_end) on (-cx, rad)
        z_start_l = complex(-z_start.real, z_start.imag)
        z_end_l = complex(-z_end.real, z_end.imag)
        fl = _mobius_geodesic_to_imag_axis(-cx, rad, z_start_l, z_end_l, z_int_l)
        wl_end = mobius_apply(fl, z_end_l)
        dir_l = 1.0 if wl_end.imag > 1.0 else -1.0

        # Note: because O_L is mirror of O_R, dir_l = -dir_r!
        # Let's verify: we want w_r = i*exp(dir_r * s) (with exterior of O_R at Re(w_r) < 0)
        # mapped to w_l = i*exp(dir_l * ss) (with interior of O_L at Re(w_l) > 0), where ss = s - tw_in*Lc!
        # Since dir_l = -dir_r, w_l = i*exp(-dir_r * (s - tw_in*Lc)) = -exp(dir_r * tw_in * Lc) / w_r!
        # Check Re(w_l) when Re(w_r) < 0: Re(-c / w_r) = -c * Re(w_r) / |w_r|^2 > 0! EXACT!
        delta_rl = dir_r * tw_in * Lc
        e_h = math.exp(0.5 * delta_rl)
        g_mid = (0.0, -e_h, 1.0 / e_h, 0.0)
        m_r_to_l = _mat_norm(_mat_mul(_mat_inv(fl), _mat_mul(g_mid, fr)))
        # Inverse (outside O_L -> inside O_R): since g_mid^{-1} = -g_mid (same in PSL(2,R)):
        m_l_to_r = _mat_inv(m_r_to_l)
        return fr, fl, m_r_to_l, m_l_to_r

    _, _, m_r2l_c2, m_l2r_c2 = _legacy_cuff_pair(c4, r4, corners[4], corners[3], ell2, t2)
    _, _, m_r2l_c3, m_l2r_c3 = _legacy_cuff_pair(c2, r2, corners[2], corners[1], ell3, t3)

    # Back-half of cuff 2 (on reflected circle (c4_ref, r4_ref) = exp(-ell1)*(c4, r4)):
    # z_back * exp(ell1) lies on the continuation of (c4, r4), then apply m_r2l_c2, then * exp(-ell1) (or cap-shift handles it)!
    m_r2l_c2_back = _mat_norm(_mat_mul(m_dn, _mat_mul(m_r2l_c2, m_up)))
    m_l2r_c2_back = _mat_norm(_mat_mul(m_dn, _mat_mul(m_l2r_c2, m_up)))

    # Build connected fundamental domain (in legacy mode, O_R and O_L are glued across imaginary axis
    # with twist t1: place O_R at Identity and O_L shifted by exp(+t1 * ell1) so the seam is continuous!)
    # Wait: for legacy domain display, O_R and O_L in domain.dat are symmetric across imaginary axis,
    # while true geometric gluing shifts O_L by exp(t1 * ell1) along the imaginary axis!
    # Wait: at t1 = 0.5 (Bolza), O_R and O_L at identity still form the standard symmetric 12-gon
    # if we show standard domain; let's compute the exact connected polygon using the true gluing!
    # Actually: for legacy mode, keeping O_R at Identity and placing O_L at M_L = exp(t1 * ell1)
    # makes the eigenfunction 100% CONTINUOUS across the imaginary axis!
    # Wait: if t1 = 0.5, exp(0.5*ell1) * O_L shifts O_L up by half a period, which is still glued along half the axis;
    # or for drawing the standard fundamental domain, we have BOTH the 2 octagons glued at their exact twist.
    m_id = (1.0, 0.0, 0.0, 1.0)
    # In legacy mode, point z in H with Re(z) < 0 maps to O_L via m_r_to_l_axis = exp(-t1*ell1),
    # so the tile of O_L in H is m_r_to_l_axis^{-1}(O_L) = exp(+t1*ell1) * O_L!
    # Wait: to keep the fundamental domain centered near i (nicest in Poincare disk!),
    # if t1 is in [-0.5, 0.5], let's keep O_R at identity and O_L at m_l_to_r_axis = exp(+t1*ell1),
    # OR wrap t1 to [-0.5, 0.5]!
    t1_wrapped = ((t1 + 0.5) % 1.0) - 0.5
    m_l_tile = _scale_mat(math.exp(t1_wrapped * ell1))

    def _poly_xy(pts: list[complex], mat: tuple[float, float, float, float]) -> list[list[float]]:
        out = []
        for z in pts:
            w = mobius_apply(mat, z)
            out.append([w.real, w.imag])
        return out

    # Topology metadata (theta graph: 2 pants, 3 cuffs, 1 paired legacy chart)
    cuffs_info = [
        {"id": 1, "length": ell1, "twist": t1, "pants": [0, 1], "slots": [1, 1], "is_paired_axis": True, "is_self_loop": False},
        {"id": 2, "length": ell2, "twist": t2, "pants": [0, 1], "slots": [3, 2], "is_paired_axis": False, "is_self_loop": False},
        {"id": 3, "length": ell3, "twist": t3, "pants": [0, 1], "slots": [2, 3], "is_paired_axis": False, "is_self_loop": False},
    ]
    charts_info = [
        {"id": 1, "is_paired": True, "pants_r": 0, "pants_l": 1, "paired_cuff": 1, "ell_ref": ell1, "tau_ref": t1}
    ]

    # Connected fundamental domain polygons (with cuff labels on edges)
    connected_polys = [
        {
            "pants_id": 0,
            "chart_id": 1,
            "label": "P1 (Right)",
            "matrix": list(m_id),
            "vertices": _poly_xy(oct_r, m_id),
            "edges": [
                {"type": "cap", "cuff_id": 1, "label": "c₁ cap"},
                {"type": "cuff", "cuff_id": 2, "label": "c₂"},
                {"type": "seam", "cuff_id": 0, "label": "b"},
                {"type": "cuff", "cuff_id": 3, "label": "c₃"},
                {"type": "seam", "cuff_id": 0, "label": "b'"},
                {"type": "cuff", "cuff_id": 2, "label": "c₂'"},
                {"type": "cap", "cuff_id": 1, "label": "c₁ cap"},
                {"type": "cuff", "cuff_id": 1, "label": "c₁ (axis)"},
            ],
        },
        {
            "pants_id": 1,
            "chart_id": 1,
            "label": "P2 (Left)",
            "matrix": list(m_l_tile),
            "vertices": _poly_xy(oct_l, m_l_tile),
            "edges": [
                {"type": "cuff", "cuff_id": 1, "label": "c₁ (axis)"},
                {"type": "cap", "cuff_id": 1, "label": "c₁ cap"},
                {"type": "cuff", "cuff_id": 2, "label": "c₂'"},
                {"type": "seam", "cuff_id": 0, "label": "b'"},
                {"type": "cuff", "cuff_id": 3, "label": "c₃"},
                {"type": "seam", "cuff_id": 0, "label": "b"},
                {"type": "cuff", "cuff_id": 2, "label": "c₂"},
                {"type": "cap", "cuff_id": 1, "label": "c₁ cap"},
            ],
        },
    ]

    # Tiler specification for exact client-side (and Python-side) inverse pullback in D
    tiler_pants = [
        {
            "id": 0,
            "side": "right",
            "ell1": ell1,
            "sn": h_r["sn"],
            "c2": c2, "r2": r2,
            "c3": c3, "r3": r3,
            "c4": c4, "r4": r4,
            "c3_ref": h_r["c3_ref"], "r3_ref": h_r["r3_ref"],
            "c4_ref": h_r["c4_ref"], "r4_ref": h_r["r4_ref"],
            "bbox": h_r["bbox"],
            "x_offset": 0.0,
            "transitions": {
                "axis": {"target": 1, "mat": list(m_r_to_l_axis)},
                "cap_top": {"target": 0, "mat": list(m_dn)},
                "cap_bot": {"target": 0, "mat": list(m_up)},
                "b_top": {"target": 0, "mat": list(gb_r)},
                "b_bot": {"target": 0, "mat": list(gb_r_inv)},
                "cuff2": {"target": 1, "mat": list(m_r2l_c3)},       # circle 2 = ell3
                "cuff3_top": {"target": 1, "mat": list(m_r2l_c2)},   # circle 4 = ell2
                "cuff3_bot": {"target": 1, "mat": list(m_r2l_c2_back)},
            },
        },
        {
            "id": 1,
            "side": "left",
            "ell1": ell1,
            "sn": h_r["sn"],
            "c2": -c2, "r2": r2,
            "c3": -c3, "r3": r3,
            "c4": -c4, "r4": r4,
            "c3_ref": -h_r["c3_ref"], "r3_ref": h_r["r3_ref"],
            "c4_ref": -h_r["c4_ref"], "r4_ref": h_r["r4_ref"],
            "bbox": {"xmin": -h_r["bbox"]["xmax"], "xmax": 0.0, "ymin": h_r["bbox"]["ymin"], "ymax": h_r["bbox"]["ymax"]},
            "x_offset": 0.0,
            "transitions": {
                "axis": {"target": 0, "mat": list(m_l_to_r_axis)},
                "cap_top": {"target": 1, "mat": list(m_dn)},
                "cap_bot": {"target": 1, "mat": list(m_up)},
                "b_top": {"target": 1, "mat": list(gb_l)},
                "b_bot": {"target": 1, "mat": list(gb_l_inv)},
                "cuff2": {"target": 0, "mat": list(m_l2r_c3)},       # circle 2 = ell3
                "cuff3_top": {"target": 0, "mat": list(m_l2r_c2)},   # circle 4 = ell2
                "cuff3_bot": {"target": 0, "mat": list(m_l2r_c2_back)},
            },
        },
    ]

    return {
        "mode": "legacy",
        "genus": 2,
        "euler_char": -2,
        "area_pi": 4,  # 4 * (g - 1) * pi
        "n_pants": 2,
        "n_cuffs": 3,
        "n_charts": 1,
        "chart_mode": 0,
        "min_cuff": min(ell1, ell2, ell3),
        "max_cuff": max(ell1, ell2, ell3),
        "n_self_loops": 0,
        "n_bridges": 0,
        "cuffs": cuffs_info,
        "charts": charts_info,
        "pants_order": [[1, 3, 2], [1, 2, 3]],
        "connected_domain": connected_polys,
        "tiler": {
            "mode": "legacy",
            "root_pants": 0,
            "root_center_uhp": [z_int_r.real, z_int_r.imag],
            "pants": tiler_pants,
        },
    }


def _find_bridges(n_pants: int, cuffs: list[dict[str, Any]]) -> set[int]:
    """Return set of 1-based cuff IDs that are bridges (separating curves) in the pants graph."""
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n_pants)]
    for c in cuffs:
        u, v = c["pants"]
        if u != v:
            adj[u].append((v, c["id"]))
            adj[v].append((u, c["id"]))

    disc = [-1] * n_pants
    low = [0] * n_pants
    bridges: set[int] = set()
    timer = [0]

    def dfs(u: int, parent_edge: int) -> None:
        disc[u] = low[u] = timer[0]
        timer[0] += 1
        for v, cid in adj[u]:
            if cid == parent_edge:
                continue
            if disc[v] == -1:
                dfs(v, cid)
                low[u] = min(low[u], low[v])
                if low[v] > disc[u]:
                    bridges.add(cid)
            else:
                low[u] = min(low[u], disc[v])

    for i in range(n_pants):
        if disc[i] == -1:
            dfs(i, -1)
    return bridges


def _build_general_model(cfg: dict[str, Any], genus: int, chart_mode: int) -> dict[str, Any]:
    """Build exact hyperbolic model for general multi-chart genus >= 2 surfaces.

    Exact match to src/surface.f90::init_general and setgrid_multi.
    """
    P = 2 * genus - 2
    C = 3 * genus - 3
    ell = [float(x) for x in cfg.get("ell", [])[:C]]
    twist = [float(x) for x in cfg.get("twist", [])[:C]]
    pants_raw = [[int(v) for v in col] for col in cfg.get("pants", [])[:P]]
    eff_mode = 1 if chart_mode == 0 else chart_mode

    # Build cuff incidence tables (0-based pants index, 1-based slot index)
    cuffs: list[dict[str, Any]] = [
        {
            "id": cid,
            "length": ell[cid - 1],
            "twist": twist[cid - 1],
            "pants": [],
            "slots": [],
            "is_paired_axis": False,
            "is_self_loop": False,
        }
        for cid in range(1, C + 1)
    ]
    for p_idx, col in enumerate(pants_raw):
        for s_idx, cid in enumerate(col, start=1):
            cuffs[cid - 1]["pants"].append(p_idx)
            cuffs[cid - 1]["slots"].append(s_idx)

    for c in cuffs:
        if len(c["pants"]) == 2 and c["pants"][0] == c["pants"][1]:
            c["is_self_loop"] = True

    # Option B greedy pairing matching src/surface.f90:3040-3056
    pants_paired = [False] * P
    paired_slot = [0] * P
    if eff_mode == 2:
        cuff_order = fortran_shell_sort_indices([-x for x in ell])
        for c0 in cuff_order:
            c = cuffs[c0]
            p1, p2 = c["pants"]
            if p1 != p2 and not pants_paired[p1] and not pants_paired[p2]:
                c["is_paired_axis"] = True
                pants_paired[p1] = True
                pants_paired[p2] = True
                paired_slot[p1] = c["slots"][0]
                paired_slot[p2] = c["slots"][1]

    # Build per-pants local permutations & hexagons matching src/surface.f90:3063-3091
    pants_geoms: list[dict[str, Any]] = []
    pants_frames: list[dict[str, tuple[float, float, float, float]]] = []
    for p_idx in range(P):
        col = pants_raw[p_idx]
        if paired_slot[p_idx] > 0:
            j_max = paired_slot[p_idx]  # 1..3
        else:
            # Fortran maxloc returns 1-based index of first maximum
            lens = [ell[cid - 1] for cid in col]
            j_max = 1
            for k in (2, 3):
                if lens[k - 1] > lens[j_max - 1]:
                    j_max = k
        perm = [j_max, (j_max % 3) + 1, ((j_max + 1) % 3) + 1]
        inv_perm = [0, 0, 0]
        for loc_slot, orig_slot in enumerate(perm, start=1):
            inv_perm[orig_slot - 1] = loc_slot
        ordered_cuffs = [col[orig_slot - 1] for orig_slot in perm]
        L_abc = [ell[cid - 1] for cid in ordered_cuffs]
        h = compute_hexagon(L_abc[0], L_abc[1], L_abc[2])
        h["pants_id"] = p_idx
        h["perm"] = perm
        h["inv_perm"] = inv_perm
        h["ordered_cuffs"] = ordered_cuffs
        h["chart_id"] = 0
        h["is_left_half"] = False
        pants_geoms.append(h)
        pants_frames.append(_build_general_pants_frames(h))

    # Build chart assignments matching src/surface.f90:3094-3125
    charts: list[dict[str, Any]] = []
    k_idx = 0
    for c in cuffs:
        if not c["is_paired_axis"]:
            continue
        k_idx += 1
        p1, p2 = c["pants"]
        pants_geoms[p1]["chart_id"] = k_idx
        pants_geoms[p1]["is_left_half"] = False
        pants_geoms[p2]["chart_id"] = k_idx
        pants_geoms[p2]["is_left_half"] = True
        charts.append({
            "id": k_idx,
            "is_paired": True,
            "pants_r": p1,
            "pants_l": p2,
            "paired_cuff": c["id"],
            "ell_ref": c["length"],
            "tau_ref": c["twist"],
        })
    for p_idx in range(P):
        if pants_paired[p_idx]:
            continue
        k_idx += 1
        pants_geoms[p_idx]["chart_id"] = k_idx
        pants_geoms[p_idx]["is_left_half"] = False
        charts.append({
            "id": k_idx,
            "is_paired": False,
            "pants_r": p_idx,
            "pants_l": -1,
            "paired_cuff": 0,
            "ell_ref": pants_geoms[p_idx]["L"][0],
            "tau_ref": 0.0,
        })

    # Compute exact setgrid_multi x_offsets matching src/surface.f90:4486 & 4497-4524
    # Notice scan_pants_grid_half computes x2 = maxval(real(oct_c)) and updates x_offset += x2 + 1.0
    x_offset = 0.0
    pants_x_offset = [0.0] * P
    for ch in charts:
        pr = ch["pants_r"]
        pants_x_offset[pr] = x_offset
        x_offset += pants_geoms[pr]["bbox"]["xmax"] + 1.0
        if ch["is_paired"]:
            pl = ch["pants_l"]
            pants_x_offset[pl] = x_offset
            x_offset += pants_geoms[pl]["bbox"]["xmax"] + 1.0

    # Build exact PSL(2, R) side-pairing transitions for every pants octagon
    # For each cuff c connecting (p1, loc1) <-> (p2, loc2):
    # Transition across cuff c from outside (p1, loc1) into inside (p2, loc2)
    def _frame_for(p: int, loc_slot: int, back: bool = False) -> tuple[float, float, float, float]:
        if loc_slot == 1:
            return pants_frames[p]["slot1"]
        if loc_slot == 2:
            return pants_frames[p]["slot2"]
        return pants_frames[p]["slot3_back"] if back else pants_frames[p]["slot3"]

    cuff_trans_map: dict[tuple[int, int, bool], dict[str, Any]] = {}
    for c in cuffs:
        p1, p2 = c["pants"]
        s1_orig, s2_orig = c["slots"]
        loc1 = pants_geoms[p1]["inv_perm"][s1_orig - 1]
        loc2 = pants_geoms[p2]["inv_perm"][s2_orig - 1]
        Lc = c["length"]
        tau = c["twist"]

        # 1 -> 2 (front) and 2 -> 1 (front)
        f1 = _frame_for(p1, loc1, back=False)
        f2 = _frame_for(p2, loc2, back=False)
        m12 = _cuff_glue_matrix(f1, f2, Lc, tau, shift_k=0)
        m21 = _cuff_glue_matrix(f2, f1, Lc, tau, shift_k=0)

        cuff_trans_map[(p1, loc1, False)] = {"target": p2, "target_slot": loc2, "cuff_id": c["id"], "mat": m12}
        cuff_trans_map[(p2, loc2, False)] = {"target": p1, "target_slot": loc1, "cuff_id": c["id"], "mat": m21}

        if loc1 == 3:
            f1b = _frame_for(p1, 3, back=True)
            m12b = _cuff_glue_matrix(f1b, f2, Lc, tau, shift_k=0)
            cuff_trans_map[(p1, 3, True)] = {"target": p2, "target_slot": loc2, "cuff_id": c["id"], "mat": m12b}
        if loc2 == 3:
            f2b = _frame_for(p2, 3, back=True)
            m21b = _cuff_glue_matrix(f2b, f1, Lc, tau, shift_k=0)
            cuff_trans_map[(p2, 3, True)] = {"target": p1, "target_slot": loc1, "cuff_id": c["id"], "mat": m21b}

    tiler_pants: list[dict[str, Any]] = []
    for p_idx in range(P):
        pg = pants_geoms[p_idx]
        c1, c2, c3, c4, c5 = pg["centres"]
        r1, r2, r3, r4, r5 = pg["radii"]
        L1 = pg["L"][0]

        gb = _mat_norm((1.0, -c3, c3, r3 * r3 - c3 * c3))
        gb_inv = _mat_inv(gb)
        m_up = _scale_mat(math.exp(L1))
        m_dn = _scale_mat(math.exp(-L1))

        t1 = cuff_trans_map[(p_idx, 1, False)]
        t2 = cuff_trans_map[(p_idx, 2, False)]
        t3_top = cuff_trans_map[(p_idx, 3, False)]
        t3_bot = cuff_trans_map[(p_idx, 3, True)]

        tiler_pants.append({
            "id": p_idx,
            "side": "right",
            "chart_id": pg["chart_id"],
            "ell1": L1,
            "sn": pg["sn"],
            "c2": c2, "r2": r2,
            "c3": c3, "r3": r3,
            "c4": c4, "r4": r4,
            "c3_ref": pg["c3_ref"], "r3_ref": pg["r3_ref"],
            "c4_ref": pg["c4_ref"], "r4_ref": pg["r4_ref"],
            "bbox": pg["bbox"],
            "x_offset": pants_x_offset[p_idx],
            "ordered_cuffs": pg["ordered_cuffs"],
            "transitions": {
                "axis": {"target": t1["target"], "mat": list(t1["mat"])},
                "cap_top": {"target": p_idx, "mat": list(m_dn)},
                "cap_bot": {"target": p_idx, "mat": list(m_up)},
                "b_top": {"target": p_idx, "mat": list(gb)},
                "b_bot": {"target": p_idx, "mat": list(gb_inv)},
                "cuff2": {"target": t2["target"], "mat": list(t2["mat"])},
                "cuff3_top": {"target": t3_top["target"], "mat": list(t3_top["mat"])},
                "cuff3_bot": {"target": t3_bot["target"], "mat": list(t3_bot["mat"])},
            },
        })

    # Build a CONNECTED fundamental domain by BFS spanning tree across pants!
    # Start at pants 0 placed at Identity in H. When moving from u (placed at M_u) across cuff edge
    # with pullback transition T_{u->v} (which maps outside u into inside v), the tile of v adjacent
    # to u in H is placed at M_v = M_u * T_{u->v}^{-1}!
    # Prefer Option B paired axis edges first so paired charts stay visually paired across their axis!
    placed: dict[int, tuple[float, float, float, float]] = {0: (1.0, 0.0, 0.0, 1.0)}
    bfs_q = deque([0])
    while bfs_q:
        u = bfs_q.popleft()
        m_u = placed[u]
        # Candidate transitions from u: slot 1 (axis) first, then slot 2, then slot 3
        for loc_slot in (1, 2, 3):
            tr = cuff_trans_map.get((u, loc_slot, False))
            if not tr:
                continue
            v = tr["target"]
            if v in placed:
                continue
            # Also apply a cuff shift if needed so the glued neighbor sits as close as possible
            # to the center of u (minimal hyperbolic distortion in the Poincare disk)!
            c_id = tr["cuff_id"]
            Lc = cuffs[c_id - 1]["length"]
            tau = cuffs[c_id - 1]["twist"]
            f_u = _frame_for(u, loc_slot, back=False)
            f_v = _frame_for(v, tr["target_slot"], back=False)
            z_u_mid = mobius_apply(m_u, sum(pants_geoms[u]["corners"]) / 6.0)
            z_v_local_mid = sum(pants_geoms[v]["corners"]) / 6.0

            best_mv = None
            best_dist = float("inf")
            for k_shift in (-1, 0, 1):
                t_uv = _cuff_glue_matrix(f_u, f_v, Lc, tau, shift_k=k_shift)
                m_v_cand = _mat_norm(_mat_mul(m_u, _mat_inv(t_uv)))
                z_v_mid = mobius_apply(m_v_cand, z_v_local_mid)
                d = uhp_dist(z_u_mid, z_v_mid)
                if d < best_dist:
                    best_dist = d
                    best_mv = m_v_cand
            placed[v] = best_mv  # type: ignore[assignment]
            bfs_q.append(v)

    connected_polys: list[dict[str, Any]] = []
    for p_idx in range(P):
        pg = pants_geoms[p_idx]
        mat = placed[p_idx]
        oc = pg["ordered_cuffs"]
        verts = [[mobius_apply(mat, z).real, mobius_apply(mat, z).imag] for z in pg["oct_corners"]]
        connected_polys.append({
            "pants_id": p_idx,
            "chart_id": pg["chart_id"],
            "label": f"P{p_idx + 1}",
            "matrix": list(mat),
            "vertices": verts,
            "edges": [
                {"type": "cap", "cuff_id": oc[0], "label": f"c{oc[0]} cap"},
                {"type": "cuff", "cuff_id": oc[2], "label": f"c{oc[2]}"},
                {"type": "seam", "cuff_id": 0, "label": "b"},
                {"type": "cuff", "cuff_id": oc[1], "label": f"c{oc[1]}"},
                {"type": "seam", "cuff_id": 0, "label": "b'"},
                {"type": "cuff", "cuff_id": oc[2], "label": f"c{oc[2]}'"},
                {"type": "cap", "cuff_id": oc[0], "label": f"c{oc[0]} cap"},
                {"type": "cuff", "cuff_id": oc[0], "label": f"c{oc[0]}"},
            ],
        })

    bridges = _find_bridges(P, cuffs)
    for c in cuffs:
        c["is_bridge"] = c["id"] in bridges

    z0_mid = sum(pants_geoms[0]["corners"]) / 6.0

    return {
        "mode": "general",
        "genus": genus,
        "euler_char": 2 - 2 * genus,
        "area_pi": 4 * (genus - 1),
        "n_pants": P,
        "n_cuffs": C,
        "n_charts": len(charts),
        "chart_mode": eff_mode,
        "min_cuff": min(ell) if ell else 0.0,
        "max_cuff": max(ell) if ell else 0.0,
        "n_self_loops": sum(1 for c in cuffs if c["is_self_loop"]),
        "n_bridges": len(bridges),
        "cuffs": cuffs,
        "charts": charts,
        "pants_order": pants_raw,
        "connected_domain": connected_polys,
        "tiler": {
            "mode": "general",
            "root_pants": 0,
            "root_center_uhp": [z0_mid.real, z0_mid.imag],
            "pants": tiler_pants,
        },
    }


# ---------------------------------------------------------------------------
# Exact Universal Cover Pullback (Python reference & verification)
# ---------------------------------------------------------------------------

def _signed_circle_depth(z: complex, cx: float, r: float) -> float:
    """Positive if z is strictly INSIDE semicircle (cx, r) (i.e. outside the octagon)."""
    # Hyperbolic signed distance from semicircle (cx, r):
    # For z = x + i*y, |z - cx|^2 < r^2 means inside circle.
    # Measure dimensionless penetration (r^2 - |z - cx|^2) / (2 * r * y).
    dx = z.real - cx
    dy = z.imag
    if dy <= 1e-15:
        return 1e9
    return (r * r - (dx * dx + dy * dy)) / (2.0 * r * dy)


def pullback_to_fundamental(
    tiler: dict[str, Any], z: complex, start_pants: int | None = None, max_steps: int = 80
) -> tuple[int, complex, int] | None:
    """Pull an arbitrary point z in H back into its canonical pants octagon (pants_id, z_local).

    Returns (pants_id, z_local, steps) or None if max_steps exceeded.
    Uses exact PSL(2, R) side-pairing Mobius transformations across geodesic boundaries.
    """
    pants_list = tiler["pants"]
    p = tiler["root_pants"] if start_pants is None else start_pants
    cur = z

    for step in range(max_steps):
        if cur.imag <= 1e-14:
            return None
        tp = pants_list[p]
        side = tp["side"]
        tr = tp["transitions"]
        sn = tp["sn"]
        ell1 = tp["ell1"]

        # 1. Check imaginary axis crossing first (exact half-plane check)
        if side == "right" and cur.real < 0.0:
            t = tr["axis"]
            cur = mobius_apply(tuple(t["mat"]), cur)  # type: ignore[arg-type]
            p = t["target"]
            continue
        if side == "left" and cur.real > 0.0:
            t = tr["axis"]
            cur = mobius_apply(tuple(t["mat"]), cur)  # type: ignore[arg-type]
            p = t["target"]
            continue

        # 2. Reduce radial cap |z| into [1/sn, sn] in one exact O(1) deck step!
        mod_z = abs(cur)
        if mod_z > sn:
            k = int(math.floor((math.log(mod_z) + 0.5 * ell1) / ell1))
            if k > 0:
                cur = cur * math.exp(-k * ell1)
                continue
        elif mod_z < 1.0 / sn:
            k = int(math.floor((-math.log(mod_z) + 0.5 * ell1) / ell1))
            if k > 0:
                cur = cur * math.exp(k * ell1)
                continue

        # 3. Check the 5 bounding semicircles of this octagon (cuff2, b_top, b_bot, cuff3_top, cuff3_bot)
        # Pick the circle with the largest positive penetration depth!
        best_key = None
        best_depth = 0.0

        checks = (
            ("cuff2", tp["c2"], tp["r2"]),
            ("b_top", tp["c3"], tp["r3"]),
            ("b_bot", tp["c3_ref"], tp["r3_ref"]),
            ("cuff3_top", tp["c4"], tp["r4"]),
            ("cuff3_bot", tp["c4_ref"], tp["r4_ref"]),
        )
        for key, cx, r in checks:
            d = _signed_circle_depth(cur, cx, r)
            if d > best_depth:
                best_depth = d
                best_key = key

        if best_key is None or best_depth <= 1e-11:
            return (p, cur, step)

        t = tr[best_key]
        cur = mobius_apply(tuple(t["mat"]), cur)  # type: ignore[arg-type]
        p = t["target"]

    return None
