"""Parser, validator, and serializer for hypermodes Fortran &input namelists."""

from __future__ import annotations

import re
from collections import Counter, deque
from typing import Any


DEFAULT_CONFIG: dict[str, Any] = {
    "task": 6,
    "genus": 2,
    "chart_mode": 0,
    "svd_mode": 0,
    "ell1": 4.896904895356152,
    "ell2": 3.057141838961996,
    "ell3": 3.057141838961996,
    "t1": 0.5,
    "t2": 0.0,
    "t3": 0.0,
    "ell": [4.896904895356152, 3.057141838961996, 3.057141838961996],
    "twist": [0.5, 0.0, 0.0],
    "pants": [[1, 3, 2], [1, 2, 3]],
    "target_err": None,
    "N": 35,
    "nb1": 20,
    "nr": 10,
    "lam0": 0.0,
    "lam1": 20.0,
    "dlam1": 0.001,
    "dlam2": 0.2,
    "ouf": "sig",
    "ouf2": "eig",
    "ouf3": "eig2",
    "ouf4": "error_estimates",
    "nsig": 6,
    "nbi": 7,
    "sig0": 0.1,
    "bisec": True,
    "tans": True,
    "dl": 0.15,
    "rtol": 1.0e-12,
    "atol": 1.0e-12,
}

INT_FIELDS = {"task", "genus", "chart_mode", "svd_mode", "N", "nb1", "nr", "nsig", "nbi"}
FLOAT_FIELDS = {
    "ell1", "ell2", "ell3", "t1", "t2", "t3",
    "target_err", "lam0", "lam1", "dlam1", "dlam2",
    "sig0", "dl", "rtol", "atol",
}
BOOL_FIELDS = {"bisec", "tans"}
STR_FIELDS = {"ouf", "ouf2", "ouf3", "ouf4"}

# Canonical lowercase -> config key mapping
CANONICAL_KEYS = {k.lower(): k for k in (INT_FIELDS | FLOAT_FIELDS | BOOL_FIELDS | STR_FIELDS)}


def _strip_comments(text: str) -> list[str]:
    """Strip Fortran '!' comments outside single/double quotes and join '&' continuations."""
    raw_lines = text.splitlines()
    cleaned_lines: list[str] = []
    for line in raw_lines:
        in_sq = False
        in_dq = False
        out_chars: list[str] = []
        for ch in line:
            if ch == "'" and not in_dq:
                in_sq = not in_sq
            elif ch == '"' and not in_sq:
                in_dq = not in_dq
            elif ch == "!" and not in_sq and not in_dq:
                break
            out_chars.append(ch)
        stripped = "".join(out_chars).strip()
        if stripped:
            cleaned_lines.append(stripped)

    joined: list[str] = []
    buf = ""
    for line in cleaned_lines:
        if line.endswith("&"):
            buf += " " + line[:-1].strip()
        else:
            if buf:
                joined.append((buf + " " + line).strip())
                buf = ""
            else:
                joined.append(line)
    if buf:
        joined.append(buf.strip())
    return joined


def _split_assignments(body: str) -> list[tuple[str, str]]:
    """Split namelist body into (lhs, rhs) pairs."""
    # Match lhs = rhs where lhs can be name or name(slice)
    pattern = re.compile(r"([A-Za-z_]\w*(?:\s*\([^)]*\))?)\s*=")
    matches = list(pattern.finditer(body))
    pairs: list[tuple[str, str]] = []
    for idx, m in enumerate(matches):
        lhs = m.group(1).strip()
        start = m.end()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(body)
        rhs = body[start:end].strip().rstrip(",").strip()
        pairs.append((lhs, rhs))
    return pairs


def _parse_value_list(rhs: str) -> list[str]:
    """Split comma/whitespace-separated Fortran namelist values, respecting quotes and repeat counts."""
    tokens: list[str] = []
    i = 0
    n = len(rhs)
    while i < n:
        while i < n and rhs[i] in " ,\t\r\n":
            i += 1
        if i >= n:
            break
        if rhs[i] in ("'", '"'):
            quote = rhs[i]
            i += 1
            start = i
            while i < n and rhs[i] != quote:
                i += 1
            tokens.append(quote + rhs[start:i] + quote)
            if i < n and rhs[i] == quote:
                i += 1
        else:
            start = i
            while i < n and rhs[i] not in " ,\t\r\n":
                i += 1
            tok = rhs[start:i]
            # Handle Fortran repeat syntax e.g. 6*3.935
            rep_match = re.fullmatch(r"(\d+)\*(.+)", tok)
            if rep_match:
                count = int(rep_match.group(1))
                val = rep_match.group(2)
                tokens.extend([val] * count)
            else:
                tokens.append(tok)
    return tokens


def _parse_float(tok: str) -> float:
    return float(tok.replace("d", "e").replace("D", "e"))


def _parse_bool(tok: str) -> bool:
    low = tok.strip().lower()
    if low in (".true.", "true", "t"):
        return True
    if low in (".false.", "false", "f"):
        return False
    raise ValueError(f"Invalid boolean token: {tok!r}")


def _parse_str(tok: str) -> str:
    tok = tok.strip()
    if (tok.startswith("'") and tok.endswith("'")) or (tok.startswith('"') and tok.endswith('"')):
        return tok[1:-1]
    return tok


def extract_leading_comments(text: str) -> str:
    """Extract leading '!' comment lines from a .dat file."""
    comments: list[str] = []
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("!"):
            comments.append(s.lstrip("!").strip())
        elif s.startswith("&"):
            break
    return "\n".join(comments)


def parse_namelist(text: str) -> dict[str, Any]:
    """Parse a Fortran &input namelist string into a structured config dictionary."""
    lines = _strip_comments(text)
    full = " ".join(lines)

    # Extract content between &input and /
    m = re.search(r"&input\b(.*?)(?:/|&end\b)", full, flags=re.IGNORECASE | re.DOTALL)
    body = m.group(1) if m else full

    cfg: dict[str, Any] = {
        "explicit_keys": [],
        "comments": extract_leading_comments(text),
    }

    ell_map: dict[int, float] = {}
    twist_map: dict[int, float] = {}
    pants_cols: dict[int, list[int]] = {}
    pants_flat: list[int] | None = None

    for lhs, rhs in _split_assignments(body):
        vals = _parse_value_list(rhs)
        if not vals:
            continue

        arr_match = re.fullmatch(r"([A-Za-z_]\w*)\s*\(([^)]+)\)", lhs)
        if arr_match:
            name = arr_match.group(1).lower()
            slice_spec = arr_match.group(2).replace(" ", "")
            if name == "ell":
                if ":" in slice_spec:
                    start_s, _ = slice_spec.split(":", 1)
                    start_idx = int(start_s) if start_s else 1
                    for offset, v in enumerate(vals):
                        ell_map[start_idx + offset] = _parse_float(v)
                else:
                    ell_map[int(slice_spec)] = _parse_float(vals[0])
            elif name == "twist":
                if ":" in slice_spec:
                    start_s, _ = slice_spec.split(":", 1)
                    start_idx = int(start_s) if start_s else 1
                    for offset, v in enumerate(vals):
                        twist_map[start_idx + offset] = _parse_float(v)
                else:
                    twist_map[int(slice_spec)] = _parse_float(vals[0])
            elif name == "pants":
                if "," in slice_spec:
                    row_s, col_s = slice_spec.split(",", 1)
                    if row_s in (":", "1:3") and ":" not in col_s:
                        col_idx = int(col_s)
                        pants_cols[col_idx] = [int(v) for v in vals[:3]]
                    elif row_s in (":", "1:3") and ":" in col_s:
                        pants_flat = [int(v) for v in vals]
                    else:
                        # Single cell pants(r, c)
                        r_idx = int(row_s)
                        c_idx = int(col_s)
                        col = pants_cols.setdefault(c_idx, [0, 0, 0])
                        if 1 <= r_idx <= 3:
                            col[r_idx - 1] = int(vals[0])
                else:
                    pants_flat = [int(v) for v in vals]
            continue

        low = lhs.lower()
        if low in CANONICAL_KEYS:
            key = CANONICAL_KEYS[low]
            cfg["explicit_keys"].append(key)
            if key in INT_FIELDS:
                cfg[key] = int(vals[0])
            elif key in FLOAT_FIELDS:
                cfg[key] = _parse_float(vals[0])
            elif key in BOOL_FIELDS:
                cfg[key] = _parse_bool(vals[0])
            elif key in STR_FIELDS:
                cfg[key] = _parse_str(vals[0])

    # Fill defaults for anything omitted
    for k, default_val in DEFAULT_CONFIG.items():
        if k not in cfg:
            cfg[k] = default_val if not isinstance(default_val, list) else [
                x[:] if isinstance(x, list) else x for x in default_val
            ]

    genus = int(cfg.get("genus", 2))
    n_cuffs = max(3, 3 * genus - 3)
    n_pants = max(2, 2 * genus - 2)

    if ell_map:
        cfg["ell"] = [ell_map.get(i + 1, 3.5) for i in range(n_cuffs)]
        cfg["explicit_keys"].append("ell")
    elif genus == 2 and any(k in cfg["explicit_keys"] for k in ("ell1", "ell2", "ell3")):
        cfg["ell"] = [float(cfg["ell1"]), float(cfg["ell2"]), float(cfg["ell3"])]

    if twist_map:
        cfg["twist"] = [twist_map.get(i + 1, 0.0) for i in range(n_cuffs)]
        cfg["explicit_keys"].append("twist")
    elif genus == 2 and any(k in cfg["explicit_keys"] for k in ("t1", "t2", "t3")):
        cfg["twist"] = [float(cfg["t1"]), float(cfg["t2"]), float(cfg["t3"])]

    if pants_cols:
        cfg["pants"] = [pants_cols.get(i + 1, [1, 2, 3]) for i in range(n_pants)]
        cfg["explicit_keys"].append("pants")
    elif pants_flat is not None:
        cfg["pants"] = [
            pants_flat[3 * i : 3 * i + 3]
            for i in range(min(n_pants, len(pants_flat) // 3))
        ]
        cfg["explicit_keys"].append("pants")
    elif genus == 2:
        cfg["pants"] = [[1, 3, 2], [1, 2, 3]]

    cfg["uses_general_mode"] = (
        genus >= 3
        or int(cfg.get("chart_mode", 0)) != 0
        or "pants" in cfg["explicit_keys"]
        or "ell" in cfg["explicit_keys"]
        or "twist" in cfg["explicit_keys"]
    )
    return cfg


def validate_topology(cfg: dict[str, Any]) -> dict[str, Any]:
    """Validate genus, cuff lengths, twists, and pants gluing graph."""
    errors: list[str] = []
    warnings: list[str] = []

    genus = int(cfg.get("genus", 2))
    if genus < 2 or genus > 20:
        errors.append(f"genus must be between 2 and 20 (got {genus}).")
        return {"valid": False, "errors": errors, "warnings": warnings}

    n_cuffs = 3 * genus - 3
    n_pants = 2 * genus - 2

    uses_general = bool(cfg.get("uses_general_mode", False)) or genus >= 3 or int(cfg.get("chart_mode", 0)) != 0

    if not uses_general and genus == 2:
        for k in ("ell1", "ell2", "ell3"):
            val = float(cfg.get(k, 0.0))
            if val <= 0.0:
                errors.append(f"{k} must be > 0 (got {val}).")
        return {"valid": len(errors) == 0, "errors": errors, "warnings": warnings}

    ell = cfg.get("ell", [])
    twist = cfg.get("twist", [])
    pants = cfg.get("pants", [])

    if len(ell) != n_cuffs:
        errors.append(f"Expected {n_cuffs} cuff lengths in ell(1:{n_cuffs}), got {len(ell)}.")
    else:
        for idx, val in enumerate(ell, start=1):
            if float(val) <= 0.0:
                errors.append(f"Cuff {idx} length must be > 0 (got {val}).")

    if len(twist) != n_cuffs:
        errors.append(f"Expected {n_cuffs} twist values in twist(1:{n_cuffs}), got {len(twist)}.")
    else:
        for idx, val in enumerate(twist, start=1):
            if abs(float(val)) > 1.0:
                warnings.append(f"Cuff {idx} twist {val} is outside [-0.5, 0.5] (valid mod 1).")

    if len(pants) != n_pants:
        errors.append(f"Expected {n_pants} pants columns for genus {genus}, got {len(pants)}.")
        return {"valid": len(errors) == 0, "errors": errors, "warnings": warnings}

    counts: Counter[int] = Counter()
    cuff_to_pants: dict[int, list[int]] = {c: [] for c in range(1, n_cuffs + 1)}

    for p_idx, col in enumerate(pants, start=1):
        if len(col) != 3:
            errors.append(f"Pants {p_idx} must have exactly 3 cuff IDs.")
            continue
        for c_id in col:
            c_int = int(c_id)
            if c_int < 1 or c_int > n_cuffs:
                errors.append(f"Pants {p_idx} references invalid cuff ID {c_int} (valid: 1..{n_cuffs}).")
            else:
                counts[c_int] += 1
                cuff_to_pants[c_int].append(p_idx - 1)

    for c_id in range(1, n_cuffs + 1):
        cnt = counts.get(c_id, 0)
        if cnt != 2:
            errors.append(f"Cuff {c_id} appears {cnt} times across pants (must appear exactly twice).")

    # Check connectivity if counts are valid
    if not errors:
        adj: list[set[int]] = [set() for _ in range(n_pants)]
        for c_id, endpoints in cuff_to_pants.items():
            if len(endpoints) == 2:
                u, v = endpoints
                adj[u].add(v)
                adj[v].add(u)
        visited = {0}
        q = deque([0])
        while q:
            cur = q.popleft()
            for nxt in adj[cur]:
                if nxt not in visited:
                    visited.add(nxt)
                    q.append(nxt)
        if len(visited) != n_pants:
            errors.append(
                f"Pants gluing graph is disconnected ({len(visited)}/{n_pants} pants reachable from pants 1)."
            )

    return {"valid": len(errors) == 0, "errors": errors, "warnings": warnings}


def format_namelist(cfg: dict[str, Any], task_override: int | None = None) -> str:
    """Serialize a structured config dictionary into a Fortran &input namelist."""
    genus = int(cfg.get("genus", 2))
    chart_mode = int(cfg.get("chart_mode", 0))
    svd_mode = int(cfg.get("svd_mode", 0))
    task = int(task_override if task_override is not None else cfg.get("task", 6))
    uses_general = bool(cfg.get("uses_general_mode", False)) or genus >= 3 or chart_mode != 0

    lines: list[str] = ["&input"]
    lines.append(f"task = {task}")
    lines.append(f"genus = {genus}")
    lines.append(f"chart_mode = {chart_mode}")
    lines.append(f"svd_mode = {svd_mode}")

    if uses_general:
        n_cuffs = 3 * genus - 3
        n_pants = 2 * genus - 2
        ell = [float(x) for x in cfg.get("ell", [])[:n_cuffs]]
        twist = [float(x) for x in cfg.get("twist", [])[:n_cuffs]]
        pants = cfg.get("pants", [])[:n_pants]
        lines.append(f"ell(1:{n_cuffs}) = " + ", ".join(f"{x:.15g}" for x in ell))
        lines.append(f"twist(1:{n_cuffs}) = " + ", ".join(f"{x:.15g}" for x in twist))
        for idx, col in enumerate(pants, start=1):
            lines.append(f"pants(:, {idx}) = {int(col[0])}, {int(col[1])}, {int(col[2])}")
    else:
        lines.append(f"ell1 = {float(cfg.get('ell1', 4.896904895356152)):.16g}")
        lines.append(f"ell2 = {float(cfg.get('ell2', 3.057141838961996)):.16g}")
        lines.append(f"ell3 = {float(cfg.get('ell3', 3.057141838961996)):.16g}")
        lines.append(f"t1 = {float(cfg.get('t1', 0.5)):.15g}")
        lines.append(f"t2 = {float(cfg.get('t2', 0.0)):.15g}")
        lines.append(f"t3 = {float(cfg.get('t3', 0.0)):.15g}")

    target_err = cfg.get("target_err")
    if target_err is not None and str(target_err).strip() != "":
        lines.append(f"target_err = {float(target_err):.6e}")

    for k in ("N", "nb1", "nr"):
        if cfg.get(k) is not None and str(cfg.get(k)).strip() != "":
            lines.append(f"{k} = {int(cfg[k])}")

    lines.append(f"lam0 = {float(cfg.get('lam0', 0.0)):.15g}")
    lines.append(f"lam1 = {float(cfg.get('lam1', 20.0)):.15g}")
    if cfg.get("dlam1") is not None and str(cfg.get("dlam1")).strip() != "":
        lines.append(f"dlam1 = {float(cfg['dlam1']):.15g}")
    lines.append(f"dlam2 = {float(cfg.get('dlam2', 0.2)):.15g}")

    lines.append(f"ouf = '{cfg.get('ouf', 'sig')}'")
    lines.append(f"ouf2 = '{cfg.get('ouf2', 'eig')}'")
    lines.append(f"ouf3 = '{cfg.get('ouf3', 'eig2')}'")
    lines.append(f"ouf4 = '{cfg.get('ouf4', 'error_estimates')}'")

    lines.append(f"nsig = {int(cfg.get('nsig', 6))}")
    lines.append(f"nbi = {int(cfg.get('nbi', 7))}")
    lines.append(f"sig0 = {float(cfg.get('sig0', 0.1)):.15g}")
    lines.append(f"bisec = {'.true.' if cfg.get('bisec', True) else '.false.'}")
    lines.append(f"tans = {'.true.' if cfg.get('tans', True) else '.false.'}")
    lines.append(f"dl = {float(cfg.get('dl', 0.15)):.15g}")
    lines.append(f"rtol = {float(cfg.get('rtol', 1.0e-12)):.6e}")
    lines.append(f"atol = {float(cfg.get('atol', 1.0e-12)):.6e}")
    lines.append("/")
    return "\n".join(lines) + "\n"
