/* Full Poincare Disk Universal-Cover Eigenfunction Tiler & Pullback Engine
 *
 * Evaluates eigenfunctions across the entire Poincare disk D = H / Gamma
 * using exact PSL(2, R) side-pairing Mobius transformations and bilinear
 * interpolation on unpacked per-pants Float32 grids from hypermodes task=5.
 */

window.HyperDiskTiler = (() => {
  function decodeFloat32B64(b64) {
    const bin = atob(b64);
    const len = bin.length;
    const bytes = new Uint8Array(len);
    for (let i = 0; i < len; i++) bytes[i] = bin.charCodeAt(i);
    return new Float32Array(bytes.buffer);
  }

  function decodePsiGrids(psi) {
    if (!psi || !psi.pants_grids) return [];
    if (psi._decodedGrids) return psi._decodedGrids;
    const decoded = psi.pants_grids.map((g) => ({
      pants_id: g.pants_id,
      x0: g.x0,
      y0: g.y0,
      dx: g.dx,
      dy: g.dy,
      nx: g.nx,
      ny: g.ny,
      x_offset: g.x_offset || 0,
      modes: (g.modes_f32_b64 || []).map(decodeFloat32B64),
    }));
    psi._decodedGrids = decoded;
    return decoded;
  }

  function colormapRgb(t, cmap) {
    t = t < 0 ? 0 : (t > 1 ? 1 : t);
    if (cmap === "rdbu") {
      if (t < 0.5) {
        const s = t * 2;
        return [
          (24 + s * 224) | 0,
          (86 + s * 164) | 0,
          (176 + s * 76) | 0,
        ];
      }
      const s = (t - 0.5) * 2;
      return [
        (248 - s * 64) | 0,
        (250 - s * 226) | 0,
        (252 - s * 214) | 0,
      ];
    }
    if (cmap === "twilight") {
      // Deep cyan-blue -> near-black zero -> bright amber-red
      if (t < 0.5) {
        const s = 1 - t * 2;
        return [(18 + s * 28) | 0, (24 + s * 168) | 0, (38 + s * 212) | 0];
      }
      const s = (t - 0.5) * 2;
      return [(18 + s * 234) | 0, (24 + s * 145 * Math.pow(s, 0.7)) | 0, (38 - s * 20) | 0];
    }
    if (cmap === "plasma") {
      const r = Math.min(255, Math.max(0, (255 * (0.05 + 1.12 * t)) | 0));
      const g = Math.min(255, Math.max(0, (255 * Math.pow(t, 1.75)) | 0));
      const b = Math.min(255, Math.max(0, (255 * (0.58 - 0.52 * Math.abs(t - 0.32))) | 0));
      return [r, g, b];
    }
    // Viridis
    const r = Math.min(255, Math.max(0, (255 * (-0.28 + 1.28 * t)) | 0));
    const g = Math.min(255, Math.max(0, (255 * Math.sin(t * Math.PI * 0.85)) | 0));
    const b = Math.min(255, Math.max(0, (255 * (0.56 - 0.46 * t)) | 0));
    return [r, g, b];
  }

  // Inverse Cayley transform matching uhpToDisk in topology.js
  function diskToUhp(u, v) {
    const wr = v;
    const wi = -u;
    const denom = (1 - wr) * (1 - wr) + wi * wi;
    if (denom < 1e-18) return [0, 1e6];
    const reRatio = (1 - wr * wr - wi * wi) / denom;
    const imRatio = (2 * wi) / denom;
    return [-imRatio, reRatio];
  }

  // Exact Poincare disk Mobius automorphism bringing center (au, av) to origin:
  // Applied in reverse (display pixel w -> universal cover point w') via (w + a) / (1 + conj(a)*w)
  function diskRecenter(u, v, au, av) {
    if (au === 0 && av === 0) return [u, v];
    // Map in standard complex coordinate w = u + i*v
    const nr = u + au;
    const ni = v + av;
    const dr = 1 + au * u + av * v;
    const di = au * v - av * u;
    const d2 = dr * dr + di * di;
    if (d2 < 1e-18) return [u, v];
    return [(nr * dr + ni * di) / d2, (ni * dr - nr * di) / d2];
  }

  function mobiusApplyXY(mat, x, y) {
    const a = mat[0], b = mat[1], c = mat[2], d = mat[3];
    const nr = a * x + b;
    const ni = a * y;
    const dr = c * x + d;
    const di = c * y;
    const d2 = dr * dr + di * di;
    return [(nr * dr + ni * di) / d2, (ni * dr - nr * di) / d2];
  }

  function invMat2(mat) {
    const a = mat[0], b = mat[1], c = mat[2], d = mat[3];
    const det = a * d - b * c;
    return [d / det, -b / det, -c / det, a / det];
  }

  // Exact PSL(2, R) pullback of z=(x, y) in H into canonical pants octagon.
  // Returns { pid, x, y, steps, tileHash } or null.
  function pullbackUhp(tiler, x, y, maxSteps = 72) {
    const pants = tiler.pants;
    let pid = tiler.root_pants || 0;
    let cx = x, cy = y;
    let hash = (pid + 1) * 2654435761;

    for (let step = 0; step < maxSteps; step++) {
      if (cy <= 1e-13 || !Number.isFinite(cx) || !Number.isFinite(cy)) return null;
      const tp = pants[pid];
      const tr = tp.transitions;

      // 1. Axis half-plane check
      if (tp.side === "right" && cx < 0) {
        const t = tr.axis;
        const m = t.mat;
        const nr = m[0] * cx + m[1], ni = m[0] * cy;
        const dr = m[2] * cx + m[3], di = m[2] * cy;
        const d2 = dr * dr + di * di;
        cx = (nr * dr + ni * di) / d2;
        cy = (ni * dr - nr * di) / d2;
        pid = t.target;
        hash = ((hash ^ 11) * 16777619) | 0;
        continue;
      }
      if (tp.side === "left" && cx > 0) {
        const t = tr.axis;
        const m = t.mat;
        const nr = m[0] * cx + m[1], ni = m[0] * cy;
        const dr = m[2] * cx + m[3], di = m[2] * cy;
        const d2 = dr * dr + di * di;
        cx = (nr * dr + ni * di) / d2;
        cy = (ni * dr - nr * di) / d2;
        pid = t.target;
        hash = ((hash ^ 13) * 16777619) | 0;
        continue;
      }

      // 2. Cap reduction |z| into [1/sn, sn] in one step
      const mod2 = cx * cx + cy * cy;
      const sn = tp.sn;
      const ell1 = tp.ell1;
      if (mod2 > sn * sn) {
        const k = Math.floor((0.5 * Math.log(mod2) + 0.5 * ell1) / ell1);
        if (k > 0) {
          const fac = Math.exp(-k * ell1);
          cx *= fac;
          cy *= fac;
          hash = ((hash ^ (100 + k)) * 16777619) | 0;
          continue;
        }
      } else if (mod2 < 1 / (sn * sn)) {
        const k = Math.floor((-0.5 * Math.log(mod2) + 0.5 * ell1) / ell1);
        if (k > 0) {
          const fac = Math.exp(k * ell1);
          cx *= fac;
          cy *= fac;
          hash = ((hash ^ (200 + k)) * 16777619) | 0;
          continue;
        }
      }

      // 3. Check 5 bounding semicircles and pick deepest penetration
      let bestDepth = 1e-11;
      let bestKey = 0; // 1:cuff2, 2:b_top, 3:b_bot, 4:cuff3_top, 5:cuff3_bot
      const inv2y = 0.5 / cy;

      let dx, d;
      dx = cx - tp.c2;
      d = (tp.r2 * tp.r2 - (dx * dx + cy * cy)) * inv2y / tp.r2;
      if (d > bestDepth) { bestDepth = d; bestKey = 1; }

      dx = cx - tp.c3;
      d = (tp.r3 * tp.r3 - (dx * dx + cy * cy)) * inv2y / tp.r3;
      if (d > bestDepth) { bestDepth = d; bestKey = 2; }

      dx = cx - tp.c3_ref;
      d = (tp.r3_ref * tp.r3_ref - (dx * dx + cy * cy)) * inv2y / tp.r3_ref;
      if (d > bestDepth) { bestDepth = d; bestKey = 3; }

      dx = cx - tp.c4;
      d = (tp.r4 * tp.r4 - (dx * dx + cy * cy)) * inv2y / tp.r4;
      if (d > bestDepth) { bestDepth = d; bestKey = 4; }

      dx = cx - tp.c4_ref;
      d = (tp.r4_ref * tp.r4_ref - (dx * dx + cy * cy)) * inv2y / tp.r4_ref;
      if (d > bestDepth) { bestDepth = d; bestKey = 5; }

      if (bestKey === 0) {
        return { pid, x: cx, y: cy, steps: step, tileHash: hash };
      }

      const t = bestKey === 1 ? tr.cuff2
        : bestKey === 2 ? tr.b_top
        : bestKey === 3 ? tr.b_bot
        : bestKey === 4 ? tr.cuff3_top
        : tr.cuff3_bot;
      const m = t.mat;
      const nr = m[0] * cx + m[1], ni = m[0] * cy;
      const dr = m[2] * cx + m[3], di = m[2] * cy;
      const d2 = dr * dr + di * di;
      cx = (nr * dr + ni * di) / d2;
      cy = (ni * dr - nr * di) / d2;
      pid = t.target;
      hash = ((hash ^ (bestKey * 37 + pid)) * 16777619) | 0;
    }
    return null;
  }

  // Test if (x, y) lies inside canonical octagon of pants tp (used for domain-only mode)
  function isInsideOctagon(tp, cx, cy) {
    if (cy <= 1e-12) return false;
    if (tp.side === "right" && cx < -1e-9) return false;
    if (tp.side === "left" && cx > 1e-9) return false;
    const mod2 = cx * cx + cy * cy;
    const sn = tp.sn;
    if (mod2 > sn * sn * (1 + 1e-7) || mod2 < (1 - 1e-7) / (sn * sn)) return false;
    let dx;
    dx = cx - tp.c2; if (dx * dx + cy * cy < tp.r2 * tp.r2 * (1 - 1e-7)) return false;
    dx = cx - tp.c3; if (dx * dx + cy * cy < tp.r3 * tp.r3 * (1 - 1e-7)) return false;
    dx = cx - tp.c3_ref; if (dx * dx + cy * cy < tp.r3_ref * tp.r3_ref * (1 - 1e-7)) return false;
    dx = cx - tp.c4; if (dx * dx + cy * cy < tp.r4 * tp.r4 * (1 - 1e-7)) return false;
    dx = cx - tp.c4_ref; if (dx * dx + cy * cy < tp.r4_ref * tp.r4_ref * (1 - 1e-7)) return false;
    return true;
  }

  // Bilinear interpolation on unpacked Float32 grid (skips NaN outside points; 3x3 seam fallback)
  function sampleGridBilinear(grid, modeArr, x, y) {
    const nx = grid.nx, ny = grid.ny;
    if (!nx || !ny || !modeArr) return NaN;
    const fx = (x - grid.x0) / grid.dx;
    const fy = (y - grid.y0) / grid.dy;
    const ix = Math.floor(fx);
    const iy = Math.floor(fy);
    const tx = fx - ix;
    const ty = fy - iy;

    let wSum = 0;
    let vSum = 0;

    if (ix >= 0 && ix < nx && iy >= 0 && iy < ny) {
      const v00 = modeArr[iy * nx + ix];
      if (!Number.isNaN(v00)) { const w = (1 - tx) * (1 - ty); wSum += w; vSum += w * v00; }
    }
    if (ix + 1 >= 0 && ix + 1 < nx && iy >= 0 && iy < ny) {
      const v10 = modeArr[iy * nx + ix + 1];
      if (!Number.isNaN(v10)) { const w = tx * (1 - ty); wSum += w; vSum += w * v10; }
    }
    if (ix >= 0 && ix < nx && iy + 1 >= 0 && iy + 1 < ny) {
      const v01 = modeArr[(iy + 1) * nx + ix];
      if (!Number.isNaN(v01)) { const w = (1 - tx) * ty; wSum += w; vSum += w * v01; }
    }
    if (ix + 1 >= 0 && ix + 1 < nx && iy + 1 >= 0 && iy + 1 < ny) {
      const v11 = modeArr[(iy + 1) * nx + ix + 1];
      if (!Number.isNaN(v11)) { const w = tx * ty; wSum += w; vSum += w * v11; }
    }

    if (wSum > 1e-6) return vSum / wSum;

    // Nearest valid neighbor in 5x5 window (eliminates seam slivers near |z| < 1)
    let bestD2 = Infinity;
    let bestV = NaN;
    const cx = Math.round(fx);
    const cy = Math.round(fy);
    for (let dy = -2; dy <= 2; dy++) {
      const jy = cy + dy;
      if (jy < 0 || jy >= ny) continue;
      const rowOff = jy * nx;
      for (let dx = -2; dx <= 2; dx++) {
        const jx = cx + dx;
        if (jx < 0 || jx >= nx) continue;
        const v = modeArr[rowOff + jx];
        if (!Number.isNaN(v)) {
          const d2 = (jx - fx) * (jx - fx) + (jy - fy) * (jy - fy);
          if (d2 < bestD2) { bestD2 = d2; bestV = v; }
        }
      }
    }
    return bestV;
  }

  // Lightweight tessellation overlay for Tab 1 (Surface Geometry) when "Tile D" is enabled
  function drawTessellationOverlay(ctx, tiler, cx, cy, rad, opts) {
    const size = Math.min(460, Math.max(200, Math.floor(rad * 2)));
    const off = document.createElement("canvas");
    off.width = size;
    off.height = size;
    const octx = off.getContext("2d");
    const img = octx.createImageData(size, size);
    const data = img.data;
    const hashes = new Int32Array(size * size);
    const half = size / 2;

    for (let py = 0; py < size; py++) {
      const v = (half - py) / half;
      const v2 = v * v;
      for (let px = 0; px < size; px++) {
        const u = (px - half) / half;
        const r2 = u * u + v2;
        if (r2 >= 0.985 * 0.985) continue;
        const [x, y] = diskToUhp(u, v);
        const res = pullbackUhp(tiler, x, y, 48);
        if (res) {
          hashes[py * size + px] = res.tileHash || 1;
        }
      }
    }

    const alpha = Math.round(255 * ((opts && opts.alpha) || 0.4));
    for (let py = 0; py < size - 1; py++) {
      for (let px = 0; px < size - 1; px++) {
        const idx = py * size + px;
        const h0 = hashes[idx];
        if (!h0) continue;
        const hr = hashes[idx + 1];
        const hd = hashes[idx + size];
        if ((hr && hr !== h0) || (hd && hd !== h0)) {
          const p4 = idx * 4;
          data[p4] = 148;
          data[p4 + 1] = 163;
          data[p4 + 2] = 184;
          data[p4 + 3] = alpha;
        }
      }
    }
    octx.putImageData(img, 0, 0);
    ctx.drawImage(off, cx - rad, cy - rad, rad * 2, rad * 2);
  }

  // Main renderer for full Poincare disk (or fundamental-domain-only disk) eigenfunction plot
  function renderPsiDisk(canvas, psi, modeIdx, view, opts) {
    const t0 = performance.now();
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.parentElement.getBoundingClientRect();
    const w = Math.max(240, Math.floor(rect.width));
    const h = Math.max(240, Math.floor(rect.height));
    if (canvas.width !== w * dpr || canvas.height !== h * dpr) {
      canvas.width = w * dpr;
      canvas.height = h * dpr;
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    const tiler = psi.tiler;
    const grids = decodePsiGrids(psi);
    const gridByPid = new Map();
    grids.forEach((g) => gridByPid.set(g.pants_id, g));

    const maxAbs = psi.mode_stats?.[modeIdx]?.max_abs || 1.0;
    const {
      fullTiling = true,
      cmap = "rdbu",
      showNodal = true,
      showDomain = true,
      showTilingGrid = false,
      recenter = { u: 0, v: 0 },
      interactive = false,
    } = opts || {};

    const rad = Math.min(w, h) * 0.455;
    const cx = w / 2, cy = h / 2;

    // Precompute inverse matrices for connected fundamental domain if domain-only mode
    const domainPolys = psi.connected_domain || [];
    const domainInv = !fullTiling
      ? domainPolys.map((p) => ({ pid: p.pants_id, inv: invMat2(p.matrix) }))
      : null;

    // Render onto an offscreen pixel buffer covering the visible canvas!
    // Resolution adapts cleanly during drag for 60fps, full crispness at rest.
    const stepPx = interactive ? 2 : 1;
    const rw = Math.max(64, Math.floor(w / stepPx));
    const rh = Math.max(64, Math.floor(h / stepPx));
    const off = document.createElement("canvas");
    off.width = rw;
    off.height = rh;
    const octx = off.getContext("2d");
    const img = octx.createImageData(rw, rh);
    const data = img.data;

    const field = new Float32Array(rw * rh);
    field.fill(NaN);
    const tileHashes = showTilingGrid ? new Int32Array(rw * rh) : null;

    const invScale = 1.0 / (view.scale * rad);
    const baseOx = view.ox + cx * view.scale;
    const baseOy = view.oy + cy * view.scale;
    const au = recenter.u || 0;
    const av = recenter.v || 0;
    const rMax2 = 0.992 * 0.992;

    let shadedPixels = 0;

    for (let py = 0; py < rh; py++) {
      const screenY = (py + 0.5) * stepPx;
      const v0 = (baseOy - screenY) * invScale;
      const v02 = v0 * v0;
      const rowOff = py * rw;

      for (let px = 0; px < rw; px++) {
        const screenX = (px + 0.5) * stepPx;
        const u0 = (screenX - baseOx) * invScale;
        const r2 = u0 * u0 + v02;
        if (r2 >= rMax2) continue;

        const [u, v] = diskRecenter(u0, v0, au, av);
        if (u * u + v * v >= 0.996 * 0.996) continue;
        const [ux, uy] = diskToUhp(u, v);

        let pid = -1, lx = 0, ly = 0, thash = 0;
        if (fullTiling) {
          const res = pullbackUhp(tiler, ux, uy, 72);
          if (!res) continue;
          pid = res.pid;
          lx = res.x;
          ly = res.y;
          thash = res.tileHash || 1;
        } else {
          // Fundamental-domain-only mode: check connected domain tiles
          for (let dIdx = 0; dIdx < domainInv.length; dIdx++) {
            const item = domainInv[dIdx];
            const [tx, ty] = mobiusApplyXY(item.inv, ux, uy);
            if (isInsideOctagon(tiler.pants[item.pid], tx, ty)) {
              pid = item.pid;
              lx = tx;
              ly = ty;
              thash = dIdx + 1;
              break;
            }
          }
          if (pid < 0) continue;
        }

        const grid = gridByPid.get(pid);
        if (!grid) continue;
        const val = sampleGridBilinear(grid, grid.modes[modeIdx], lx, ly);
        if (Number.isNaN(val)) continue;

        const idx = rowOff + px;
        field[idx] = val;
        if (tileHashes) tileHashes[idx] = thash;
        shadedPixels++;

        const t = cmap === "rdbu" || cmap === "twilight"
          ? 0.5 + 0.5 * (val / maxAbs)
          : Math.abs(val) / maxAbs;
        const [r, g, b] = colormapRgb(t, cmap);
        const p4 = idx * 4;
        data[p4] = r;
        data[p4 + 1] = g;
        data[p4 + 2] = b;
        data[p4 + 3] = 255;
      }
    }

    // Continuous nodal lines (psi = 0) across the entire rendered disk!
    if (showNodal) {
      for (let py = 0; py < rh - 1; py++) {
        const rowOff = py * rw;
        for (let px = 0; px < rw - 1; px++) {
          const idx = rowOff + px;
          const v0 = field[idx];
          if (Number.isNaN(v0)) continue;
          const vr = field[idx + 1];
          const vd = field[idx + rw];
          if ((!Number.isNaN(vr) && v0 * vr < 0) || (!Number.isNaN(vd) && v0 * vd < 0)) {
            const p4 = idx * 4;
            data[p4] = 10;
            data[p4 + 1] = 14;
            data[p4 + 2] = 22;
            data[p4 + 3] = 235;
          }
        }
      }
    }

    // Optional full hyperbolic tessellation seam lines
    if (showTilingGrid && tileHashes) {
      for (let py = 0; py < rh - 1; py++) {
        const rowOff = py * rw;
        for (let px = 0; px < rw - 1; px++) {
          const idx = rowOff + px;
          const h0 = tileHashes[idx];
          if (!h0) continue;
          const hr = tileHashes[idx + 1];
          const hd = tileHashes[idx + rw];
          if ((hr && hr !== h0) || (hd && hd !== h0)) {
            const p4 = idx * 4;
            data[p4] = Math.min(255, data[p4] * 0.45 + 140);
            data[p4 + 1] = Math.min(255, data[p4 + 1] * 0.45 + 155);
            data[p4 + 2] = Math.min(255, data[p4 + 2] * 0.45 + 175);
            data[p4 + 3] = 255;
          }
        }
      }
    }

    octx.putImageData(img, 0, 0);

    // Draw dark Poincare disk backing + rasterized field + sharp vector overlays
    ctx.save();
    ctx.translate(view.ox, view.oy);
    ctx.scale(view.scale, view.scale);
    ctx.beginPath();
    ctx.arc(cx, cy, rad, 0, Math.PI * 2);
    ctx.fillStyle = "#0b1220";
    ctx.fill();
    ctx.restore();

    ctx.drawImage(off, 0, 0, w, h);

    // Vector overlays: fundamental domain boundary + disk rim
    ctx.save();
    ctx.translate(view.ox, view.oy);
    ctx.scale(view.scale, view.scale);

    if (showDomain && domainPolys.length > 0 && window.HyperTopology) {
      const toPx = (u, v) => [cx + u * rad, cy - v * rad];
      // Forward recenter inverse: w_disp = (w' - a) / (1 - conj(a)*w')
      const unRecenter = (u, v) => {
        if (au === 0 && av === 0) return [u, v];
        const nr = u - au;
        const ni = v - av;
        const dr = 1 - (au * u + av * v);
        const di = -(au * v - av * u);
        const d2 = dr * dr + di * di;
        return [(nr * dr + ni * di) / d2, (ni * dr - nr * di) / d2];
      };

      domainPolys.forEach((polyObj) => {
        const verts = polyObj.vertices;
        ctx.beginPath();
        let started = false;
        for (let i = 0; i < verts.length; i++) {
          const [x1, y1] = verts[i];
          const [x2, y2] = verts[(i + 1) % verts.length];
          for (const [gx, gy] of window.HyperTopology.uhpGeodesicPoints(x1, y1, x2, y2, 18)) {
            const [u1, v1] = window.HyperTopology.uhpToDisk(gx, gy);
            const [ud, vd] = unRecenter(u1, v1);
            const [px, py] = toPx(ud, vd);
            if (!started) { ctx.moveTo(px, py); started = true; }
            else ctx.lineTo(px, py);
          }
        }
        ctx.closePath();
        ctx.strokeStyle = "rgba(255, 255, 255, 0.82)";
        ctx.lineWidth = 1.6 / view.scale;
        ctx.stroke();
      });
    }

    // Crisp Poincare disk boundary circle
    ctx.beginPath();
    ctx.arc(cx, cy, rad, 0, Math.PI * 2);
    ctx.strokeStyle = "#64748b";
    ctx.lineWidth = 1.8 / view.scale;
    ctx.stroke();

    ctx.restore();

    const elapsedMs = performance.now() - t0;
    return { elapsedMs, shadedPixels, rw, rh };
  }

  // Hover query at screen pixel (mx, my) in Poincare disk mode
  function queryPsiDisk(canvas, psi, modeIdx, view, opts, screenX, screenY) {
    const rect = canvas.getBoundingClientRect();
    const w = rect.width, h = rect.height;
    const rad = Math.min(w, h) * 0.455;
    const cx = w / 2, cy = h / 2;
    const invScale = 1.0 / (view.scale * rad);
    const u0 = (screenX - (view.ox + cx * view.scale)) * invScale;
    const v0 = ((view.oy + cy * view.scale) - screenY) * invScale;
    if (u0 * u0 + v0 * v0 >= 0.992 * 0.992) return null;

    const recenter = (opts && opts.recenter) || { u: 0, v: 0 };
    const [u, v] = diskRecenter(u0, v0, recenter.u || 0, recenter.v || 0);
    const [ux, uy] = diskToUhp(u, v);
    const res = pullbackUhp(psi.tiler, ux, uy, 72);
    if (!res) return null;
    const grids = decodePsiGrids(psi);
    const grid = grids.find((g) => g.pants_id === res.pid);
    if (!grid) return null;
    const val = sampleGridBilinear(grid, grid.modes[modeIdx], res.x, res.y);
    return {
      u: u0, v: v0,
      uhp_x: res.x, uhp_y: res.y,
      pants_id: res.pid,
      steps: res.steps,
      val,
    };
  }

  return {
    decodePsiGrids,
    colormapRgb,
    diskToUhp,
    diskRecenter,
    pullbackUhp,
    sampleGridBilinear,
    drawTessellationOverlay,
    renderPsiDisk,
    queryPsiDisk,
  };
})();
