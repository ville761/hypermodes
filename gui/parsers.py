"""Parsers for hypermodes geometry, spectrum, error estimate, and eigenfunction files."""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any


def _parse_float_tokens(line: str) -> list[float]:
    return [float(tok.replace(",", "")) for tok in line.strip().split()]


def parse_hexagon_out(path: Path) -> list[list[dict[str, float]]]:
    """Parse hexagon.out into a list of pants blocks, each with 5 geodesic circles + corners."""
    if not path.exists():
        return []
    rows: list[dict[str, float]] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        vals = _parse_float_tokens(s)
        if len(vals) >= 4:
            rows.append({
                "cx": vals[0],
                "r": vals[1],
                "corner_re": vals[2],
                "corner_im": vals[3],
            })
    blocks: list[list[dict[str, float]]] = []
    for i in range(0, len(rows), 5):
        chunk = rows[i : i + 5]
        if len(chunk) == 5:
            blocks.append(chunk)
    return blocks


def parse_domain_dat(path: Path) -> dict[str, Any]:
    """Parse domain.dat into polygon(s) in the upper half-plane."""
    if not path.exists():
        return {"mode": "empty", "polygons": []}
    pts: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        vals = _parse_float_tokens(s)
        if len(vals) >= 2:
            pts.append([vals[0], vals[1]])

    if not pts:
        return {"mode": "empty", "polygons": []}
    if len(pts) == 12:
        return {"mode": "legacy", "polygons": [pts]}
    if len(pts) % 8 == 0:
        polys = [pts[i : i + 8] for i in range(0, len(pts), 8)]
        return {"mode": "general", "polygons": polys}
    return {"mode": "raw", "polygons": [pts]}


def parse_sigma_file(path: Path) -> dict[str, Any]:
    """Parse sig.000 / eig.000 / eig2.000 tabular files."""
    if not path.exists():
        return {"headers": [], "rows": []}
    headers: list[str] = []
    rows: list[dict[str, Any]] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("#"):
            headers = s.lstrip("#").strip().split()
            continue
        vals = _parse_float_tokens(s)
        if not vals:
            continue
        rows.append({
            "lambda": vals[0],
            "sigmas": vals[1:],
        })
    return {"headers": headers, "rows": rows}


def parse_error_estimates(path: Path) -> dict[str, Any]:
    """Parse error_estimates file (# lambda err_1 ... mult gap_ratio gram_min fine_ratio)."""
    if not path.exists():
        return {"headers": [], "rows": []}
    headers: list[str] = []
    rows: list[dict[str, Any]] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("#"):
            headers = s.lstrip("#").strip().split()
            continue
        vals = _parse_float_tokens(s)
        if len(vals) < 6:
            continue
        # Last 4 columns are mult, gap_ratio, gram_min, fine_ratio
        lam = vals[0]
        errs = vals[1:-4]
        mult = int(round(vals[-4]))
        gap_ratio = vals[-3]
        gram_min = vals[-2]
        fine_ratio = vals[-1]
        rows.append({
            "lambda": lam,
            "errors": errs,
            "err_primary": errs[0] if errs else None,
            "mult": mult,
            "gap_ratio": gap_ratio,
            "gram_min": gram_min,
            "fine_ratio": fine_ratio,
        })
    return {"headers": headers, "rows": rows}


def merge_eigenvalue_table(
    eig_data: dict[str, Any],
    eig2_data: dict[str, Any],
    err_data: dict[str, Any],
) -> list[dict[str, Any]]:
    """Combine eig.000, eig2.000, and error_estimates into a unified eigenvalue table."""
    primary_rows = eig2_data["rows"] if eig2_data["rows"] else eig_data["rows"]
    err_rows = err_data["rows"]

    table: list[dict[str, Any]] = []
    if primary_rows:
        for idx, row in enumerate(primary_rows):
            lam = row["lambda"]
            entry: dict[str, Any] = {
                "index": idx + 1,
                "lambda": lam,
                "sigmas": row["sigmas"],
                "sigma_1": row["sigmas"][0] if row["sigmas"] else None,
                "source": "eig2" if eig2_data["rows"] else "eig",
                "mult": None,
                "err_primary": None,
                "errors": [],
                "gap_ratio": None,
                "gram_min": None,
                "fine_ratio": None,
            }
            # Match closest error_estimates row if available
            if err_rows:
                best = min(err_rows, key=lambda r: abs(r["lambda"] - lam))
                if abs(best["lambda"] - lam) < 1e-2 or idx < len(err_rows):
                    if abs(best["lambda"] - lam) >= 1e-2 and idx < len(err_rows):
                        best = err_rows[idx]
                    entry.update({
                        "mult": best["mult"],
                        "err_primary": best["err_primary"],
                        "errors": best["errors"],
                        "gap_ratio": best["gap_ratio"],
                        "gram_min": best["gram_min"],
                        "fine_ratio": best["fine_ratio"],
                    })
            table.append(entry)
    elif err_rows:
        for idx, best in enumerate(err_rows):
            table.append({
                "index": idx + 1,
                "lambda": best["lambda"],
                "sigmas": [],
                "sigma_1": None,
                "source": "error_estimates",
                "mult": best["mult"],
                "err_primary": best["err_primary"],
                "errors": best["errors"],
                "gap_ratio": best["gap_ratio"],
                "gram_min": best["gram_min"],
                "fine_ratio": best["fine_ratio"],
            })
    return table


def parse_psi_data(path: Path) -> list[dict[str, Any]]:
    """Parse psi-data mapping psi.xxxx filenames to eigenvalues."""
    if not path.exists():
        return []
    items: list[dict[str, Any]] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            items.append({
                "file": parts[0],
                "lambda": float(parts[1]),
            })
    return items


def parse_psi_file(path: Path) -> dict[str, Any]:
    """Parse a psi.xxxx grid file into points, chart segments, and summary stats."""
    if not path.exists():
        return {"points": [], "n_modes": 0, "charts": [], "bounds": None}

    xs: list[float] = []
    ys: list[float] = []
    modes: list[list[float]] = []
    n_modes = 0

    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        vals = _parse_float_tokens(s)
        if len(vals) < 3:
            continue
        if n_modes == 0:
            n_modes = len(vals) - 2
            modes = [[] for _ in range(n_modes)]
        xs.append(vals[0])
        ys.append(vals[1])
        for m in range(n_modes):
            v = vals[2 + m] if 2 + m < len(vals) else 0.0
            modes[m].append(v if math.isfinite(v) else 0.0)

    if not xs:
        return {"points": [], "n_modes": 0, "charts": [], "bounds": None}

    # Estimate grid step dx, dy from consecutive distinct x/y values
    uniq_x = sorted({round(v, 9) for v in xs})
    uniq_y = sorted({round(v, 9) for v in ys})
    dx = min((uniq_x[i + 1] - uniq_x[i] for i in range(len(uniq_x) - 1) if uniq_x[i + 1] - uniq_x[i] > 1e-7), default=0.1)
    dy = min((uniq_y[i + 1] - uniq_y[i] for i in range(len(uniq_y) - 1) if uniq_y[i + 1] - uniq_y[i] > 1e-7), default=dx)

    mode_stats = []
    for m_vals in modes:
        nz = [v for v in m_vals if v != 0.0]
        vmin = min(nz) if nz else 0.0
        vmax = max(nz) if nz else 0.0
        vmax_abs = max((abs(v) for v in nz), default=1.0) or 1.0
        mode_stats.append({"min": vmin, "max": vmax, "max_abs": vmax_abs})

    return {
        "n_points": len(xs),
        "n_modes": n_modes,
        "dx": dx,
        "dy": dy,
        "bounds": {
            "xmin": min(xs),
            "xmax": max(xs),
            "ymin": min(ys),
            "ymax": max(ys),
        },
        "mode_stats": mode_stats,
        "x": xs,
        "y": ys,
        "values": modes,
    }


def extract_weyl_info(stdout_text: str) -> str | None:
    """Extract 'Weyl check: ...' line from hypermodes stdout if present."""
    for line in stdout_text.splitlines():
        if "Weyl check:" in line:
            return line.strip()
    return None
