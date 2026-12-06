/* Interactive Pants-Gluing Topology Graph & Connected Fundamental Domain Renderer */

window.HyperTopology = (() => {
  const CUFF_PALETTE = [
    "#60a5fa", "#34d399", "#f472b6", "#fbbf24", "#a78bfa",
    "#22d3ee", "#fb7185", "#4ade80", "#f97316", "#c084fc",
    "#38bdf8", "#a3e635", "#e879f9", "#facc15", "#2dd4bf",
  ];

  // Persistent node layout state keyed by signature so dragging persists across redraws
  const layoutState = {
    sig: "",
    mode: "force",
    nodes: [],
    vb: { x: 0, y: 0, w: 640, h: 500 },
    draggingNode: -1,
    panning: false,
    panStart: { x: 0, y: 0, vbx: 0, vby: 0 },
  };

  function cuffColor(cuffId) {
    if (!cuffId || cuffId <= 0) return "#94a3b8";
    return CUFF_PALETTE[(cuffId - 1) % CUFF_PALETTE.length];
  }

  function uhpToDisk(x, y) {
    const denom = x * x + (y + 1) * (y + 1);
    if (denom < 1e-18) return [0, -1];
    const u = (x * x + y * y - 1) / denom;
    const v = (-2 * x) / denom;
    return [-v, u];
  }

  function uhpGeodesicPoints(x1, y1, x2, y2, steps = 22) {
    const pts = [];
    if (Math.abs(x1 - x2) < 1e-7) {
      for (let i = 0; i <= steps; i++) {
        const t = i / steps;
        pts.push([x1, y1 + t * (y2 - y1)]);
      }
      return pts;
    }
    const cx = (x2 * x2 + y2 * y2 - (x1 * x1 + y1 * y1)) / (2 * (x2 - x1));
    const r = Math.hypot(x1 - cx, y1);
    if (!Number.isFinite(r) || r > 1e6) {
      for (let i = 0; i <= steps; i++) {
        const t = i / steps;
        pts.push([x1 + t * (x2 - x1), y1 + t * (y2 - y1)]);
      }
      return pts;
    }
    const a1 = Math.atan2(y1, x1 - cx);
    const a2 = Math.atan2(y2, x2 - cx);
    for (let i = 0; i <= steps; i++) {
      const t = i / steps;
      const a = a1 + t * (a2 - a1);
      pts.push([cx + r * Math.cos(a), r * Math.sin(a)]);
    }
    return pts;
  }

  function computeLayout(model, layoutMode) {
    const P = model.n_pants;
    const W = 640, H = 500;
    const cx = W / 2, cy = H / 2;
    const sig = `${P}:${layoutMode}:${JSON.stringify(model.pants_order)}:${model.chart_mode}`;
    if (layoutState.sig === sig && layoutState.nodes.length === P) {
      return layoutState.nodes;
    }

    const R = P === 2 ? 120 : Math.min(185, 95 + P * 9);
    const nodes = [];
    for (let i = 0; i < P; i++) {
      const ang = -Math.PI / 2 + (2 * Math.PI * i) / P;
      nodes.push({
        id: i,
        x: cx + R * Math.cos(ang),
        y: cy + R * Math.sin(ang),
      });
    }

    if (layoutMode === "force" && P >= 3) {
      // Deterministic spring-repulsion with stronger attraction on Option B paired axis edges
      const edges = (model.cuffs || []).filter((c) => c.pants.length === 2 && c.pants[0] !== c.pants[1]);
      const idealLen = Math.max(76, Math.min(145, 360 / Math.sqrt(P)));
      const pairLen = idealLen * 0.62;
      const iters = P <= 16 ? 220 : 140;

      // Slight deterministic symmetry break for planar/prism separation
      for (let i = 0; i < P; i++) {
        nodes[i].x += ((i % 3) - 1) * 4.5;
        nodes[i].y += (((i * 7) % 5) - 2) * 3.5;
      }

      for (let it = 0; it < iters; it++) {
        const temp = (1 - it / iters) * 18 + 0.5;
        const fx = new Float64Array(P);
        const fy = new Float64Array(P);

        // Pairwise repulsion
        for (let i = 0; i < P; i++) {
          for (let j = i + 1; j < P; j++) {
            let dx = nodes[i].x - nodes[j].x;
            let dy = nodes[i].y - nodes[j].y;
            let d = Math.hypot(dx, dy) || 0.1;
            const rep = (idealLen * idealLen) / d;
            fx[i] += (dx / d) * rep;
            fy[i] += (dy / d) * rep;
            fx[j] -= (dx / d) * rep;
            fy[j] -= (dy / d) * rep;
          }
        }

        // Edge springs
        for (const e of edges) {
          const [u, v] = e.pants;
          const dx = nodes[v].x - nodes[u].x;
          const dy = nodes[v].y - nodes[u].y;
          const d = Math.hypot(dx, dy) || 0.1;
          const target = e.is_paired_axis ? pairLen : idealLen;
          const k = e.is_paired_axis ? 2.1 : 0.9;
          const f = k * ((d - target) / idealLen) * 14;
          fx[u] += (dx / d) * f;
          fy[u] += (dy / d) * f;
          fx[v] -= (dx / d) * f;
          fy[v] -= (dy / d) * f;
        }

        // Gentle gravity to center
        for (let i = 0; i < P; i++) {
          fx[i] += (cx - nodes[i].x) * 0.06;
          fy[i] += (cy - nodes[i].y) * 0.06;
          const mag = Math.hypot(fx[i], fy[i]) || 1;
          const step = Math.min(mag, temp);
          nodes[i].x += (fx[i] / mag) * step;
          nodes[i].y += (fy[i] / mag) * step;
        }
      }

      // Normalize bounding box into viewport with comfortable margin
      let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
      for (const n of nodes) {
        xmin = Math.min(xmin, n.x); xmax = Math.max(xmax, n.x);
        ymin = Math.min(ymin, n.y); ymax = Math.max(ymax, n.y);
      }
      const spanX = Math.max(1, xmax - xmin);
      const spanY = Math.max(1, ymax - ymin);
      const scale = Math.min((W - 150) / spanX, (H - 130) / spanY, 1.35);
      const midX = (xmin + xmax) / 2, midY = (ymin + ymax) / 2;
      for (const n of nodes) {
        n.x = cx + (n.x - midX) * scale;
        n.y = cy + (n.y - midY) * scale;
      }
    }

    layoutState.sig = sig;
    layoutState.mode = layoutMode;
    layoutState.nodes = nodes;
    return nodes;
  }

  function resetTopoView(svg) {
    layoutState.vb = { x: 0, y: 0, w: 640, h: 500 };
    if (svg) svg.setAttribute("viewBox", "0 0 640 500");
  }

  function renderTopologySvg(svg, model, opts) {
    if (!svg || !model) return;
    const {
      layoutMode = "force",
      showCharts = true,
      showLabels = true,
      highlightCuff = null,
      highlightPants = null,
      onHover = null,
      onSelectCuff = null,
      onNodeMoved = null,
    } = opts || {};

    const nodes = computeLayout(model, layoutMode);
    const cuffs = model.cuffs || [];
    const charts = model.charts || [];
    const minL = model.min_cuff || 1;
    const maxL = model.max_cuff || minL;

    svg.setAttribute("viewBox", `${layoutState.vb.x} ${layoutState.vb.y} ${layoutState.vb.w} ${layoutState.vb.h}`);

    const parts = [];
    parts.push(`<defs>
      <filter id="glowSoft" x="-30%" y="-30%" width="160%" height="160%">
        <feGaussianBlur stdDeviation="3" result="b" />
        <feMerge><feMergeNode in="b"/><feMergeNode in="SourceGraphic"/></feMerge>
      </filter>
    </defs>`);

    // 1. Cylinder Chart Halos (Option B paired capsules / Option A rings)
    if (showCharts && charts.length > 0) {
      charts.forEach((ch) => {
        const col = CUFF_PALETTE[(ch.id - 1) % CUFF_PALETTE.length];
        if (ch.is_paired && ch.pants_r >= 0 && ch.pants_l >= 0) {
          const n1 = nodes[ch.pants_r];
          const n2 = nodes[ch.pants_l];
          if (!n1 || !n2) return;
          const dx = n2.x - n1.x, dy = n2.y - n1.y;
          const dist = Math.hypot(dx, dy) || 1;
          const ang = (Math.atan2(dy, dx) * 180) / Math.PI;
          const mx = (n1.x + n2.x) / 2, my = (n1.y + n2.y) / 2;
          const capW = dist + 68;
          const capH = 62;
          parts.push(
            `<g transform="translate(${mx.toFixed(1)},${my.toFixed(1)}) rotate(${ang.toFixed(1)})">` +
            `<rect x="${(-capW / 2).toFixed(1)}" y="${(-capH / 2).toFixed(1)}" width="${capW.toFixed(1)}" height="${capH}" rx="${capH / 2}" ` +
            `fill="${col}14" stroke="${col}88" stroke-width="1.4" stroke-dasharray="5 4"/>` +
            `<text x="0" y="${(-capH / 2 - 5).toFixed(1)}" fill="${col}" opacity="0.85" font-size="10" font-family="monospace" text-anchor="middle">Chart C${ch.id}</text>` +
            `</g>`
          );
        } else if (ch.pants_r >= 0) {
          const n = nodes[ch.pants_r];
          if (!n) return;
          parts.push(
            `<circle cx="${n.x.toFixed(1)}" cy="${n.y.toFixed(1)}" r="29" fill="${col}10" stroke="${col}77" stroke-width="1.3" stroke-dasharray="4 3"/>`
          );
        }
      });
    }

    // 2. Group parallel edges so multi-edges fan out cleanly
    const pairGroups = new Map();
    cuffs.forEach((c) => {
      if (c.pants.length !== 2) return;
      const [u, v] = c.pants;
      if (u === v) return;
      const key = u < v ? `${u}-${v}` : `${v}-${u}`;
      if (!pairGroups.has(key)) pairGroups.set(key, []);
      pairGroups.get(key).push(c);
    });

    const W = 640, H = 500;
    const cx = W / 2, cy = H / 2;

    cuffs.forEach((c) => {
      if (c.pants.length !== 2) return;
      const [u, v] = c.pants;
      const isHi = highlightCuff === c.id || highlightPants === u || highlightPants === v;
      const dim = (highlightCuff != null || highlightPants != null) && !isHi;
      const color = c.is_paired_axis ? "#fbbf24" : (c.is_self_loop ? "#f472b6" : cuffColor(c.id));
      const normL = maxL > minL ? (c.length - minL) / (maxL - minL) : 0.5;
      const strokeW = (c.is_paired_axis ? 3.4 : 1.7 + normL * 1.8) + (isHi ? 1.5 : 0);
      const opacity = dim ? 0.22 : (isHi ? 1.0 : 0.88);
      const lenStr = Number(c.length).toFixed(2);
      const twNum = Number(c.twist || 0);
      const twStr = Math.abs(twNum) > 1e-6 ? ` τ=${twNum.toFixed(2)}` : "";
      const label = `c${c.id} · ${lenStr}${twStr}`;

      if (u === v) {
        const n = nodes[u];
        const dx = n.x - cx, dy = n.y - cy;
        const norm = Math.hypot(dx, dy) || 1;
        const ux = dx / norm, uy = dy / norm;
        const px = -uy, py = ux;
        const c1x = n.x + ux * 86 + px * 46;
        const c1y = n.y + uy * 86 + py * 46;
        const c2x = n.x + ux * 86 - px * 46;
        const c2y = n.y + uy * 86 - py * 46;
        const lx = n.x + ux * 74;
        const ly = n.y + uy * 74;
        parts.push(
          `<g class="topo-edge" data-cuff="${c.id}" style="cursor:pointer" opacity="${opacity}">` +
          `<path d="M ${n.x.toFixed(1)} ${n.y.toFixed(1)} C ${c1x.toFixed(1)} ${c1y.toFixed(1)}, ${c2x.toFixed(1)} ${c2y.toFixed(1)}, ${n.x.toFixed(1)} ${n.y.toFixed(1)}" ` +
          `fill="none" stroke="${color}" stroke-width="${strokeW.toFixed(1)}" stroke-dasharray="6 3"/>` +
          (showLabels || isHi
            ? `<rect x="${(lx - 42).toFixed(1)}" y="${(ly - 9).toFixed(1)}" width="84" height="16" rx="4" fill="#080c12" stroke="${color}66" stroke-width="0.9"/>` +
              `<text x="${lx.toFixed(1)}" y="${(ly + 2.5).toFixed(1)}" fill="${color}" font-size="9.5" font-family="monospace" text-anchor="middle">${label}</text>`
            : "") +
          `</g>`
        );
        return;
      }

      const key = u < v ? `${u}-${v}` : `${v}-${u}`;
      const grp = pairGroups.get(key) || [c];
      const posInGrp = grp.indexOf(c);
      const count = grp.length;

      const n1 = nodes[u], n2 = nodes[v];
      const mx = (n1.x + n2.x) / 2, my = (n1.y + n2.y) / 2;
      const dx = n2.x - n1.x, dy = n2.y - n1.y;
      const dist = Math.hypot(dx, dy) || 1;
      const nx = -dy / dist, ny = dx / dist;

      const spread = count === 1 ? 0 : (posInGrp - (count - 1) / 2) * 52;
      const ctrlX = mx + nx * spread;
      const ctrlY = my + ny * spread;
      // Point at t=0.5 on quadratic Bezier
      const lx = 0.25 * n1.x + 0.5 * ctrlX + 0.25 * n2.x;
      const ly = 0.25 * n1.y + 0.5 * ctrlY + 0.25 * n2.y;
      const pillW = Math.max(54, label.length * 6.0 + 12);
      const dash = c.is_bridge ? ` stroke-dasharray="7 3"` : "";

      parts.push(
        `<g class="topo-edge" data-cuff="${c.id}" style="cursor:pointer" opacity="${opacity}">` +
        `<path d="M ${n1.x.toFixed(1)} ${n1.y.toFixed(1)} Q ${ctrlX.toFixed(1)} ${ctrlY.toFixed(1)} ${n2.x.toFixed(1)} ${n2.y.toFixed(1)}" ` +
        `fill="none" stroke="transparent" stroke-width="14"/>` +
        `<path d="M ${n1.x.toFixed(1)} ${n1.y.toFixed(1)} Q ${ctrlX.toFixed(1)} ${ctrlY.toFixed(1)} ${n2.x.toFixed(1)} ${n2.y.toFixed(1)}" ` +
        `fill="none" stroke="${color}" stroke-width="${strokeW.toFixed(1)}"${dash} ${isHi ? 'filter="url(#glowSoft)"' : ""}/>` +
        (showLabels && (model.n_cuffs <= 24 || isHi)
          ? `<rect x="${(lx - pillW / 2).toFixed(1)}" y="${(ly - 8.5).toFixed(1)}" width="${pillW.toFixed(1)}" height="16" rx="4" fill="#080c12" fill-opacity="0.92" stroke="${color}66" stroke-width="0.9"/>` +
            `<text x="${lx.toFixed(1)}" y="${(ly + 2.5).toFixed(1)}" fill="${color}" font-size="9.5" font-family="monospace" text-anchor="middle">${label}</text>`
          : "") +
        `</g>`
      );
    });

    // 3. Pants Nodes with cyclic cuff order sub-label
    const nodeR = model.n_pants > 16 ? 15 : 20;
    nodes.forEach((n) => {
      const isHi = highlightPants === n.id;
      const dim = (highlightPants != null && !isHi);
      const col = model.pants_order?.[n.id] || [];
      const ringCol = isHi ? "#60a5fa" : "#94a3b8";
      parts.push(
        `<g class="topo-node" data-pants="${n.id}" style="cursor:grab" opacity="${dim ? 0.45 : 1}">` +
        `<circle cx="${n.x.toFixed(1)}" cy="${n.y.toFixed(1)}" r="${nodeR}" fill="#172234" stroke="${ringCol}" stroke-width="${isHi ? 2.8 : 2}"/>` +
        `<text x="${n.x.toFixed(1)}" y="${(n.y + (nodeR > 16 ? 1 : 4)).toFixed(1)}" fill="#f8fafc" font-size="${nodeR > 16 ? 11.5 : 10}" font-weight="700" font-family="sans-serif" text-anchor="middle">P${n.id + 1}</text>` +
        (nodeR > 16 && col.length === 3
          ? `<text x="${n.x.toFixed(1)}" y="${(n.y + 12.5).toFixed(1)}" fill="#8fa3ba" font-size="7.5" font-family="monospace" text-anchor="middle">${col.join("·")}</text>`
          : "") +
        `</g>`
      );
    });

    svg.innerHTML = parts.join("");

    // Bind edge/node hover & drag listeners
    svg.querySelectorAll(".topo-edge").forEach((el) => {
      const cid = parseInt(el.dataset.cuff, 10);
      el.addEventListener("mouseenter", () => onHover && onHover({ type: "cuff", id: cid }));
      el.addEventListener("mouseleave", () => onHover && onHover(null));
      el.addEventListener("click", (e) => {
        e.stopPropagation();
        if (onSelectCuff) onSelectCuff(cid);
      });
    });

    svg.querySelectorAll(".topo-node").forEach((el) => {
      const pid = parseInt(el.dataset.pants, 10);
      el.addEventListener("mouseenter", () => onHover && onHover({ type: "pants", id: pid }));
      el.addEventListener("mouseleave", () => onHover && onHover(null));
      el.addEventListener("mousedown", (e) => {
        e.stopPropagation();
        layoutState.draggingNode = pid;
      });
    });

    // Attach SVG pan/zoom/drag once
    if (!svg._topoBound) {
      svg._topoBound = true;
      const clientToSvg = (clientX, clientY) => {
        const rect = svg.getBoundingClientRect();
        const x = layoutState.vb.x + ((clientX - rect.left) / (rect.width || 1)) * layoutState.vb.w;
        const y = layoutState.vb.y + ((clientY - rect.top) / (rect.height || 1)) * layoutState.vb.h;
        return { x, y };
      };

      svg.addEventListener("mousedown", (e) => {
        if (layoutState.draggingNode >= 0) return;
        layoutState.panning = true;
        layoutState.panStart = {
          x: e.clientX, y: e.clientY,
          vbx: layoutState.vb.x, vby: layoutState.vb.y,
        };
      });

      window.addEventListener("mousemove", (e) => {
        if (layoutState.draggingNode >= 0) {
          const pt = clientToSvg(e.clientX, e.clientY);
          const node = layoutState.nodes[layoutState.draggingNode];
          if (node) {
            node.x = pt.x;
            node.y = pt.y;
            if (svg._onNodeMoved) svg._onNodeMoved();
          }
        } else if (layoutState.panning) {
          const rect = svg.getBoundingClientRect();
          const dx = ((e.clientX - layoutState.panStart.x) / (rect.width || 1)) * layoutState.vb.w;
          const dy = ((e.clientY - layoutState.panStart.y) / (rect.height || 1)) * layoutState.vb.h;
          layoutState.vb.x = layoutState.panStart.vbx - dx;
          layoutState.vb.y = layoutState.panStart.vby - dy;
          svg.setAttribute("viewBox", `${layoutState.vb.x} ${layoutState.vb.y} ${layoutState.vb.w} ${layoutState.vb.h}`);
        }
      });

      window.addEventListener("mouseup", () => {
        layoutState.draggingNode = -1;
        layoutState.panning = false;
      });

      svg.addEventListener("wheel", (e) => {
        e.preventDefault();
        const factor = e.deltaY < 0 ? 0.9 : 1.11;
        const pt = clientToSvg(e.clientX, e.clientY);
        const nw = Math.max(180, Math.min(2400, layoutState.vb.w * factor));
        const nh = Math.max(140, Math.min(1900, layoutState.vb.h * factor));
        const ratioW = nw / layoutState.vb.w;
        const ratioH = nh / layoutState.vb.h;
        layoutState.vb.x = pt.x - (pt.x - layoutState.vb.x) * ratioW;
        layoutState.vb.y = pt.y - (pt.y - layoutState.vb.y) * ratioH;
        layoutState.vb.w = nw;
        layoutState.vb.h = nh;
        svg.setAttribute("viewBox", `${layoutState.vb.x} ${layoutState.vb.y} ${layoutState.vb.w} ${layoutState.vb.h}`);
      }, { passive: false });
    }
    svg._onNodeMoved = onNodeMoved;
  }

  /* ---------------- Connected Fundamental Domain & Tiling Renderer ---------------- */

  function drawConnectedDomain(canvas, model, view, opts) {
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.parentElement.getBoundingClientRect();
    const w = Math.max(220, Math.floor(rect.width));
    const h = Math.max(220, Math.floor(rect.height));
    if (canvas.width !== w * dpr || canvas.height !== h * dpr) {
      canvas.width = w * dpr;
      canvas.height = h * dpr;
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    if (!model || !model.connected_domain || model.connected_domain.length === 0) {
      ctx.fillStyle = "#64748b";
      ctx.font = "13px sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("Select or configure a valid surface to view its fundamental domain.", w / 2, h / 2);
      return;
    }

    const {
      proj = "disk",
      showLabels = true,
      showTiling = false,
      highlightCuff = null,
      highlightPants = null,
    } = opts || {};

    const polys = model.connected_domain;

    ctx.save();
    ctx.translate(view.ox, view.oy);
    ctx.scale(view.scale, view.scale);

    if (proj === "disk") {
      const rad = Math.min(w, h) * 0.44;
      const cx = w / 2, cy = h / 2;
      const toPx = (u, v) => [cx + u * rad, cy - v * rad];

      // Disk background
      ctx.beginPath();
      ctx.arc(cx, cy, rad, 0, Math.PI * 2);
      ctx.fillStyle = "#0b1220";
      ctx.fill();

      // Optional full hyperbolic tessellation overlay rendered via disk_tiler
      if (showTiling && window.HyperDiskTiler && model.tiler) {
        window.HyperDiskTiler.drawTessellationOverlay(ctx, model.tiler, cx, cy, rad, {
          alpha: 0.42,
        });
      }

      // Unit circle rim
      ctx.beginPath();
      ctx.arc(cx, cy, rad, 0, Math.PI * 2);
      ctx.strokeStyle = "#475569";
      ctx.lineWidth = 1.6 / view.scale;
      ctx.stroke();

      // Draw each pants octagon in the connected spanning-tree domain
      polys.forEach((polyObj) => {
        const verts = polyObj.vertices;
        const pColor = cuffColor((polyObj.chart_id || polyObj.pants_id + 1));
        const isHiPants = highlightPants === polyObj.pants_id;

        // Fill polygon
        ctx.beginPath();
        let started = false;
        let sumU = 0, sumV = 0, nPts = 0;
        for (let i = 0; i < verts.length; i++) {
          const [x1, y1] = verts[i];
          const [x2, y2] = verts[(i + 1) % verts.length];
          for (const [gx, gy] of uhpGeodesicPoints(x1, y1, x2, y2, 18)) {
            const [u, v] = uhpToDisk(gx, gy);
            const [px, py] = toPx(u, v);
            if (!started) { ctx.moveTo(px, py); started = true; }
            else ctx.lineTo(px, py);
            sumU += u; sumV += v; nPts++;
          }
        }
        ctx.closePath();
        ctx.fillStyle = isHiPants ? pColor + "48" : pColor + "20";
        ctx.fill();

        // Stroke each edge colored by its cuff ID
        for (let i = 0; i < verts.length; i++) {
          const edge = polyObj.edges?.[i] || {};
          const [x1, y1] = verts[i];
          const [x2, y2] = verts[(i + 1) % verts.length];
          const gPts = uhpGeodesicPoints(x1, y1, x2, y2, 18);
          const isHiEdge = highlightCuff != null && edge.cuff_id === highlightCuff;
          const eColor = edge.type === "cuff" ? cuffColor(edge.cuff_id)
            : (edge.type === "seam" ? "#64748b" : "#334155");

          ctx.beginPath();
          gPts.forEach(([gx, gy], idx) => {
            const [u, v] = uhpToDisk(gx, gy);
            const [px, py] = toPx(u, v);
            if (idx === 0) ctx.moveTo(px, py);
            else ctx.lineTo(px, py);
          });
          ctx.strokeStyle = isHiEdge ? "#ffffff" : eColor;
          ctx.lineWidth = (isHiEdge ? 3.2 : (edge.type === "cuff" ? 1.9 : 1.0)) / view.scale;
          if (edge.type === "seam" || edge.type === "cap") {
            ctx.setLineDash([4 / view.scale, 3 / view.scale]);
          } else {
            ctx.setLineDash([]);
          }
          ctx.stroke();
          ctx.setLineDash([]);

          if (showLabels && edge.type === "cuff" && (polys.length <= 8 || isHiEdge)) {
            const mid = gPts[Math.floor(gPts.length / 2)];
            const [mu, mv] = uhpToDisk(mid[0], mid[1]);
            const [mpx, mpy] = toPx(mu, mv);
            ctx.fillStyle = isHiEdge ? "#ffffff" : eColor;
            ctx.font = `${Math.max(8, 10 / view.scale)}px monospace`;
            ctx.textAlign = "center";
            ctx.fillText(edge.label || "", mpx, mpy - 3 / view.scale);
          }
        }

        // Pants label at centroid
        if (nPts > 0 && polys.length <= 16) {
          const [cpx, cpy] = toPx(sumU / nPts, sumV / nPts);
          ctx.fillStyle = "#e2e8f0";
          ctx.font = `600 ${Math.max(9, 11 / view.scale)}px sans-serif`;
          ctx.textAlign = "center";
          ctx.fillText(polyObj.label, cpx, cpy + 4 / view.scale);
        }
      });
    } else {
      // Upper Half-Plane view of connected fundamental domain
      let xmin = Infinity, xmax = -Infinity, ymax = 0;
      polys.forEach((p) => p.vertices.forEach(([x, y]) => {
        if (x < xmin) xmin = x;
        if (x > xmax) xmax = x;
        if (y > ymax) ymax = y;
      }));
      if (!Number.isFinite(xmin)) { xmin = -5; xmax = 5; ymax = 5; }
      const padX = (xmax - xmin) * 0.14 || 1;
      xmin -= padX; xmax += padX;
      ymax = Math.max(ymax * 1.12, 1.0);
      const spanX = xmax - xmin;
      const scale = Math.min((w - 50) / spanX, (h - 50) / ymax);
      const ox = (w - spanX * scale) / 2 - xmin * scale;
      const oy = h - 30;
      const toPx = (x, y) => [ox + x * scale, oy - y * scale];

      // Real axis y = 0
      ctx.beginPath();
      ctx.moveTo(0, oy);
      ctx.lineTo(w, oy);
      ctx.strokeStyle = "#475569";
      ctx.lineWidth = 1.2 / view.scale;
      ctx.stroke();

      polys.forEach((polyObj) => {
        const verts = polyObj.vertices;
        const pColor = cuffColor((polyObj.chart_id || polyObj.pants_id + 1));
        const isHiPants = highlightPants === polyObj.pants_id;

        ctx.beginPath();
        let started = false;
        let sx = 0, sy = 0, cnt = 0;
        for (let i = 0; i < verts.length; i++) {
          const [x1, y1] = verts[i];
          const [x2, y2] = verts[(i + 1) % verts.length];
          for (const [gx, gy] of uhpGeodesicPoints(x1, y1, x2, y2, 18)) {
            const [px, py] = toPx(gx, gy);
            if (!started) { ctx.moveTo(px, py); started = true; }
            else ctx.lineTo(px, py);
            sx += gx; sy += gy; cnt++;
          }
        }
        ctx.closePath();
        ctx.fillStyle = isHiPants ? pColor + "45" : pColor + "22";
        ctx.fill();

        for (let i = 0; i < verts.length; i++) {
          const edge = polyObj.edges?.[i] || {};
          const [x1, y1] = verts[i];
          const [x2, y2] = verts[(i + 1) % verts.length];
          const gPts = uhpGeodesicPoints(x1, y1, x2, y2, 18);
          const isHiEdge = highlightCuff != null && edge.cuff_id === highlightCuff;
          const eColor = edge.type === "cuff" ? cuffColor(edge.cuff_id)
            : (edge.type === "seam" ? "#64748b" : "#334155");

          ctx.beginPath();
          gPts.forEach(([gx, gy], idx) => {
            const [px, py] = toPx(gx, gy);
            if (idx === 0) ctx.moveTo(px, py);
            else ctx.lineTo(px, py);
          });
          ctx.strokeStyle = isHiEdge ? "#ffffff" : eColor;
          ctx.lineWidth = (isHiEdge ? 3.2 : (edge.type === "cuff" ? 2.0 : 1.1)) / view.scale;
          ctx.stroke();

          if (showLabels && edge.type === "cuff" && (polys.length <= 8 || isHiEdge)) {
            const mid = gPts[Math.floor(gPts.length / 2)];
            const [mpx, mpy] = toPx(mid[0], mid[1]);
            ctx.fillStyle = isHiEdge ? "#ffffff" : eColor;
            ctx.font = `${Math.max(8, 10 / view.scale)}px monospace`;
            ctx.textAlign = "center";
            ctx.fillText(edge.label || "", mpx, mpy - 4 / view.scale);
          }
        }

        if (cnt > 0 && polys.length <= 12) {
          const [cpx, cpy] = toPx(sx / cnt, sy / cnt);
          ctx.fillStyle = "#e2e8f0";
          ctx.font = `600 ${Math.max(9, 11 / view.scale)}px sans-serif`;
          ctx.textAlign = "center";
          ctx.fillText(polyObj.label, cpx, cpy + 4 / view.scale);
        }
      });
    }

    ctx.restore();
  }

  return {
    CUFF_PALETTE,
    cuffColor,
    uhpToDisk,
    uhpGeodesicPoints,
    renderTopologySvg,
    resetTopoView,
    drawConnectedDomain,
  };
})();
