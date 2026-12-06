/* Hypermodes GUI Client */

const state = {
  config: null,
  validation: { valid: true, errors: [], warnings: [] },
  activeRunId: null,
  pollTimer: null,
  logCursor: 0,
  results: {
    hexagons: [],
    domain: { mode: "empty", polygons: [] },
    sig: { headers: [], rows: [] },
    eigenvalues: [],
    psi_list: [],
    weyl_check: null,
    work_dir: null,
  },
  psi: null,
  psiMode: 0,
  domainView: { scale: 1, ox: 0, oy: 0, dragging: false, lx: 0, ly: 0 },
  psiView: { scale: 1, ox: 0, oy: 0, dragging: false, lx: 0, ly: 0 },
};

const $ = (id) => document.getElementById(id);

async function apiGet(url) {
  const res = await fetch(url);
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || `HTTP ${res.status}`);
  return data;
}

async function apiPost(url, body) {
  const res = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || `HTTP ${res.status}`);
  return data;
}

/* ---------------- Hyperbolic Geometry Helpers ---------------- */

// Cayley transform: UHP z = x + i*y -> Poincare disk w = (z - i) / (z + i)
function uhpToDisk(x, y) {
  const denom = x * x + (y + 1) * (y + 1);
  if (denom < 1e-18) return [0, -1];
  const u = (x * x + y * y - 1) / denom;
  const v = (-2 * x) / denom;
  // Rotate by 90 deg so i -> 0, infinity -> (0, 1), 0 -> (0, -1)
  return [-v, u];
}

// Hyperbolic geodesic points in UHP between (x1, y1) and (x2, y2)
function uhpGeodesicPoints(x1, y1, x2, y2, steps = 24) {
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

/* ---------------- Initialization ---------------- */

async function init() {
  setupTabs();
  setupControls();
  setupCanvasInteractions("domainCanvas", state.domainView, drawDomain);
  setupCanvasInteractions("psiCanvas", state.psiView, drawPsi);

  try {
    const status = await apiGet("/api/status");
    const pill = $("binaryStatus");
    if (status.binary_found) {
      pill.textContent = "hypermodes ready";
      pill.classList.add("ok");
    } else {
      pill.textContent = "binary missing (run make)";
      pill.classList.add("err");
    }
    const sel = $("exampleSelect");
    for (const ex of status.examples || []) {
      const opt = document.createElement("option");
      opt.value = ex.name;
      opt.textContent = `g=${ex.genus} · ${ex.name}`;
      opt.title = ex.description;
      sel.appendChild(opt);
    }
    // Load Bolza or Klein quartic as initial preset if available
    const defaultEx = (status.examples || []).find((e) => e.name === "klein_quartic_input.dat")
      || (status.examples || [])[0];
    if (defaultEx) {
      sel.value = defaultEx.name;
      await loadExample(defaultEx.name);
    }
  } catch (err) {
    console.error(err);
  }
}

function setupTabs() {
  document.querySelectorAll("[data-side-tab]").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("[data-side-tab]").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".side-panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      const target = btn.dataset.sideTab === "form" ? "sideTabForm" : "sideTabRaw";
      $(target).classList.add("active");
      if (btn.dataset.sideTab === "raw") syncFormToRaw();
    });
  });

  document.querySelectorAll("[data-main-tab]").forEach((btn) => {
    btn.addEventListener("click", () => switchMainTab(btn.dataset.mainTab));
  });
}

function switchMainTab(name) {
  document.querySelectorAll("[data-main-tab]").forEach((b) => {
    b.classList.toggle("active", b.dataset.mainTab === name);
  });
  const map = {
    surface: "tabSurface",
    spectrum: "tabSpectrum",
    eigenfunction: "tabEigenfunction",
    console: "tabConsole",
  };
  Object.entries(map).forEach(([k, id]) => {
    $(id).classList.toggle("active", k === name);
  });
  if (name === "surface") {
    drawTopologyGraph();
    drawDomain();
  } else if (name === "spectrum") {
    drawSigPlot();
  } else if (name === "eigenfunction") {
    drawPsi();
  }
}

function setupControls() {
  $("exampleSelect").addEventListener("change", (e) => {
    if (e.target.value) loadExample(e.target.value);
  });

  $("btnImportDat").addEventListener("click", () => $("importFileInput").click());
  $("importFileInput").addEventListener("change", async (e) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const text = await file.text();
    try {
      const res = await apiPost("/api/parse-namelist", { raw_text: text });
      state.config = res.config;
      state.validation = res.validation;
      renderFormFromConfig();
      $("rawNamelist").value = text;
      drawTopologyGraph();
    } catch (err) {
      alert("Failed to parse .dat file: " + err.message);
    }
    e.target.value = "";
  });

  $("btnExportDat").addEventListener("click", async () => {
    collectConfigFromForm();
    const res = await apiPost("/api/format-namelist", { config: state.config });
    const blob = new Blob([res.raw_text], { type: "text/plain" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `hypermodes_g${state.config.genus}.dat`;
    a.click();
  });

  $("btnLoadDir").addEventListener("click", () => $("loadDirModal").classList.remove("hidden"));
  $("btnCancelLoadDir").addEventListener("click", () => $("loadDirModal").classList.add("hidden"));
  $("btnConfirmLoadDir").addEventListener("click", async () => {
    const dir = $("loadDirInput").value.trim();
    if (!dir) return;
    try {
      const res = await apiPost("/api/load-directory", { dir });
      $("loadDirModal").classList.add("hidden");
      if (res.config) {
        state.config = res.config;
        renderFormFromConfig();
        $("rawNamelist").value = res.raw_text || "";
      }
      applyResults(res);
      switchMainTab("spectrum");
    } catch (err) {
      alert("Error loading directory: " + err.message);
    }
  });

  $("btnPreviewGeom").addEventListener("click", previewGeometry);
  $("btnRun").addEventListener("click", startRun);
  $("btnCancel").addEventListener("click", cancelRun);

  $("btnApplyRaw").addEventListener("click", async () => {
    try {
      const res = await apiPost("/api/parse-namelist", { raw_text: $("rawNamelist").value });
      state.config = res.config;
      state.validation = res.validation;
      renderFormFromConfig();
      drawTopologyGraph();
    } catch (err) {
      alert("Namelist parse error: " + err.message);
    }
  });
  $("btnRefreshRaw").addEventListener("click", syncFormToRaw);

  $("inpGenus").addEventListener("change", onGenusOrModeChange);
  $("inpChartMode").addEventListener("change", onGenusOrModeChange);
  $("btnAutoGraph").addEventListener("click", generateAutoGraph);

  // Bind scalar inputs to re-validate on change
  [
    "inpSvdMode", "inpTask", "inpEll1", "inpEll2", "inpEll3", "inpT1", "inpT2", "inpT3",
    "inpLam0", "inpLam1", "inpTargetErr", "inpN", "inpNb1", "inpNr", "inpNsig",
    "inpSig0", "inpDlam1", "inpDlam2", "inpNbi", "inpDl", "inpRtol", "inpAtol",
    "inpBisec", "inpTans",
  ].forEach((id) => {
    $(id).addEventListener("change", () => {
      collectConfigFromForm();
      validateAndRenderBanner();
    });
  });

  $("domainProjSelect").addEventListener("change", () => {
    resetView(state.domainView);
    drawDomain();
  });
  $("btnResetDomainZoom").addEventListener("click", () => {
    resetView(state.domainView);
    drawDomain();
  });
  $("btnExportDomainPng").addEventListener("click", () => exportCanvasPng("domainCanvas", "fundamental_domain.png"));

  $("btnExportCsv").addEventListener("click", exportEigenvaluesCsv);

  $("btnPlotPsiLambda").addEventListener("click", () => {
    const lam = parseFloat($("psiLambdaInput").value);
    if (!Number.isFinite(lam)) {
      alert("Enter a valid eigenvalue λ.");
      return;
    }
    computeAndPlotEigenfunction(lam);
  });

  $("psiModeSelect").addEventListener("change", (e) => {
    state.psiMode = parseInt(e.target.value, 10) || 0;
    drawPsi();
  });
  $("psiProjSelect").addEventListener("change", () => {
    resetView(state.psiView);
    drawPsi();
  });
  $("psiCmapSelect").addEventListener("change", drawPsi);
  $("psiNodalToggle").addEventListener("change", drawPsi);
  $("psiDomainToggle").addEventListener("change", drawPsi);
  $("btnResetPsiZoom").addEventListener("click", () => {
    resetView(state.psiView);
    drawPsi();
  });
  $("btnExportPsiPng").addEventListener("click", () => exportCanvasPng("psiCanvas", "eigenfunction.png"));
  $("btnClearConsole").addEventListener("click", () => { $("consoleLog").textContent = ""; });

  $("sigCanvas").addEventListener("mousemove", onSigHover);
  $("psiCanvas").addEventListener("mousemove", onPsiHover);
  window.addEventListener("resize", () => {
    drawDomain();
    drawSigPlot();
    drawPsi();
  });
}

/* ---------------- Config & Form Sync ---------------- */

async function loadExample(name) {
  const res = await apiGet(`/api/example?name=${encodeURIComponent(name)}`);
  state.config = res.config;
  state.validation = res.validation;
  $("rawNamelist").value = res.raw_text;
  renderFormFromConfig();
  drawTopologyGraph();
  await previewGeometry();
}

function renderFormFromConfig() {
  const c = state.config;
  if (!c) return;
  $("inpGenus").value = c.genus ?? 2;
  $("inpChartMode").value = c.chart_mode ?? 0;
  $("inpSvdMode").value = c.svd_mode ?? 0;
  $("inpTask").value = c.task ?? 6;

  $("inpEll1").value = c.ell1 ?? 4.896904895356152;
  $("inpEll2").value = c.ell2 ?? 3.057141838961996;
  $("inpEll3").value = c.ell3 ?? 3.057141838961996;
  $("inpT1").value = c.t1 ?? 0.5;
  $("inpT2").value = c.t2 ?? 0.0;
  $("inpT3").value = c.t3 ?? 0.0;

  $("inpLam0").value = c.lam0 ?? 0.0;
  $("inpLam1").value = c.lam1 ?? 20.0;
  $("inpTargetErr").value = c.target_err != null ? c.target_err : "";
  $("inpN").value = c.N ?? 35;
  $("inpNb1").value = c.nb1 ?? 20;
  $("inpNr").value = c.nr ?? 10;
  $("inpNsig").value = c.nsig ?? 6;
  $("inpSig0").value = c.sig0 ?? 0.1;
  $("inpDlam1").value = c.dlam1 ?? 0.001;
  $("inpDlam2").value = c.dlam2 ?? 0.2;
  $("inpNbi").value = c.nbi ?? 7;
  $("inpDl").value = c.dl ?? 0.15;
  $("inpRtol").value = c.rtol ?? 1e-12;
  $("inpAtol").value = c.atol ?? 1e-12;
  $("inpBisec").checked = Boolean(c.bisec);
  $("inpTans").checked = Boolean(c.tans);

  const general = Boolean(c.uses_general_mode) || c.genus >= 3 || Number(c.chart_mode) !== 0;
  $("legacySection").classList.toggle("hidden", general);
  $("generalSection").classList.toggle("hidden", !general);

  renderCuffAndPantsTables();
  renderValidationBanner();
}

function renderCuffAndPantsTables() {
  const c = state.config;
  const g = parseInt(c.genus, 10) || 2;
  const nCuffs = 3 * g - 3;
  const nPants = 2 * g - 2;

  while ((c.ell || []).length < nCuffs) c.ell.push(3.5);
  while ((c.twist || []).length < nCuffs) c.twist.push(0.0);
  while ((c.pants || []).length < nPants) c.pants.push([1, 2, 3]);

  const cuffBody = $("cuffTable").querySelector("tbody");
  cuffBody.innerHTML = "";
  for (let i = 0; i < nCuffs; i++) {
    const tr = document.createElement("tr");
    tr.innerHTML = `
      <td>${i + 1}</td>
      <td><input type="number" step="any" min="0.01" data-cuff-ell="${i}" value="${c.ell[i]}" /></td>
      <td><input type="number" step="0.05" data-cuff-twist="${i}" value="${c.twist[i]}" /></td>
    `;
    cuffBody.appendChild(tr);
  }

  const pantsBody = $("pantsTable").querySelector("tbody");
  pantsBody.innerHTML = "";
  for (let p = 0; p < nPants; p++) {
    const col = c.pants[p] || [1, 2, 3];
    const tr = document.createElement("tr");
    tr.innerHTML = `
      <td>P${p + 1}</td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},0" value="${col[0]}" /></td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},1" value="${col[1]}" /></td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},2" value="${col[2]}" /></td>
    `;
    pantsBody.appendChild(tr);
  }

  cuffBody.querySelectorAll("input").forEach((inp) => {
    inp.addEventListener("change", () => {
      collectConfigFromForm();
      validateAndRenderBanner();
      drawTopologyGraph();
    });
  });
  pantsBody.querySelectorAll("input").forEach((inp) => {
    inp.addEventListener("change", () => {
      collectConfigFromForm();
      validateAndRenderBanner();
      drawTopologyGraph();
    });
  });
}

function collectConfigFromForm() {
  const c = state.config || {};
  c.genus = parseInt($("inpGenus").value, 10) || 2;
  c.chart_mode = parseInt($("inpChartMode").value, 10) || 0;
  c.svd_mode = parseInt($("inpSvdMode").value, 10) || 0;
  c.task = parseInt($("inpTask").value, 10) || 6;

  c.ell1 = parseFloat($("inpEll1").value) || 3.5;
  c.ell2 = parseFloat($("inpEll2").value) || 3.5;
  c.ell3 = parseFloat($("inpEll3").value) || 3.5;
  c.t1 = parseFloat($("inpT1").value) || 0.0;
  c.t2 = parseFloat($("inpT2").value) || 0.0;
  c.t3 = parseFloat($("inpT3").value) || 0.0;

  const nCuffs = 3 * c.genus - 3;
  const nPants = 2 * c.genus - 2;
  c.ell = c.ell || [];
  c.twist = c.twist || [];
  c.pants = c.pants || [];

  $("cuffTable").querySelectorAll("[data-cuff-ell]").forEach((inp) => {
    const idx = parseInt(inp.dataset.cuffEll, 10);
    c.ell[idx] = parseFloat(inp.value) || 3.5;
  });
  $("cuffTable").querySelectorAll("[data-cuff-twist]").forEach((inp) => {
    const idx = parseInt(inp.dataset.cuffTwist, 10);
    c.twist[idx] = parseFloat(inp.value) || 0.0;
  });
  $("pantsTable").querySelectorAll("[data-pants]").forEach((inp) => {
    const [p, k] = inp.dataset.pants.split(",").map((x) => parseInt(x, 10));
    if (!c.pants[p]) c.pants[p] = [1, 2, 3];
    c.pants[p][k] = parseInt(inp.value, 10) || 1;
  });
  c.ell = c.ell.slice(0, nCuffs);
  c.twist = c.twist.slice(0, nCuffs);
  c.pants = c.pants.slice(0, nPants);

  c.lam0 = parseFloat($("inpLam0").value) || 0.0;
  c.lam1 = parseFloat($("inpLam1").value) || 20.0;
  const te = $("inpTargetErr").value.trim();
  c.target_err = te ? parseFloat(te) : null;
  c.N = parseInt($("inpN").value, 10) || 35;
  c.nb1 = parseInt($("inpNb1").value, 10) || 20;
  c.nr = parseInt($("inpNr").value, 10) || 10;
  c.nsig = parseInt($("inpNsig").value, 10) || 6;
  c.sig0 = parseFloat($("inpSig0").value) || 0.1;
  c.dlam1 = parseFloat($("inpDlam1").value) || 0.001;
  c.dlam2 = parseFloat($("inpDlam2").value) || 0.2;
  c.nbi = parseInt($("inpNbi").value, 10) || 7;
  c.dl = parseFloat($("inpDl").value) || 0.15;
  c.rtol = parseFloat($("inpRtol").value) || 1e-12;
  c.atol = parseFloat($("inpAtol").value) || 1e-12;
  c.bisec = $("inpBisec").checked;
  c.tans = $("inpTans").checked;

  c.uses_general_mode = c.genus >= 3 || c.chart_mode !== 0;
  state.config = c;
}

function onGenusOrModeChange() {
  collectConfigFromForm();
  const g = state.config.genus;
  if (g >= 3 && state.config.chart_mode === 0) {
    state.config.chart_mode = 2;
    $("inpChartMode").value = 2;
  }
  state.config.uses_general_mode = g >= 3 || state.config.chart_mode !== 0;
  if (state.config.uses_general_mode && state.config.pants.length !== 2 * g - 2) {
    generateAutoGraph();
    return;
  }
  renderFormFromConfig();
  validateAndRenderBanner();
  drawTopologyGraph();
}

function generateAutoGraph() {
  collectConfigFromForm();
  const g = state.config.genus;
  const nCuffs = 3 * g - 3;
  const nPants = 2 * g - 2;
  const ell = [];
  const twist = [];
  for (let i = 0; i < nCuffs; i++) {
    ell.push(state.config.ell[i] ?? 3.5);
    twist.push(state.config.twist[i] ?? 0.0);
  }
  // Build a connected 3-regular pants graph:
  // For g=2: theta graph [1,3,2], [1,2,3]
  // For g>=3: ring of P pants with alternating single/double or ladder edges
  const pants = [];
  if (g === 2) {
    pants.push([1, 3, 2], [1, 2, 3]);
  } else {
    // Chain of g-1 pairs of pants? Better: ladder/prism-like connected 3-regular graph
    // Connect P[i] to P[(i+1)%P] with cuff i+1 (1..P), plus chord cuffs P+1..3g-3 pairing P[2k] with P[2k+1] or opposite
    // Wait: P = 2g-2, remaining cuffs = C - P = g-1 = P/2!
    // Each vertex gets 2 cycle edges + 1 matching edge -> exact 3-regular connected graph!
    for (let i = 0; i < nPants; i++) {
      const cPrev = ((i - 1 + nPants) % nPants) + 1;
      const cNext = (i % nPants) + 1;
      const cChord = nPants + 1 + (i % (g - 1));
      pants.push([cPrev, cNext, cChord]);
    }
  }
  state.config.ell = ell;
  state.config.twist = twist;
  state.config.pants = pants;
  state.config.uses_general_mode = g >= 3 || state.config.chart_mode !== 0;
  renderFormFromConfig();
  validateAndRenderBanner();
  drawTopologyGraph();
}

async function syncFormToRaw() {
  collectConfigFromForm();
  const res = await apiPost("/api/format-namelist", { config: state.config });
  $("rawNamelist").value = res.raw_text;
  state.validation = res.validation;
  renderValidationBanner();
}

async function validateAndRenderBanner() {
  const res = await apiPost("/api/format-namelist", { config: state.config });
  state.validation = res.validation;
  renderValidationBanner();
}

function renderValidationBanner() {
  const b = $("validationBanner");
  const v = state.validation;
  if (v.valid) {
    b.className = "validation-banner valid";
    const g = state.config?.genus ?? 2;
    b.textContent = v.warnings?.length
      ? `Valid (g=${g}) · Warning: ${v.warnings[0]}`
      : `Topology valid (g=${g}, ${2 * g - 2} pants, ${3 * g - 3} cuffs)`;
  } else {
    b.className = "validation-banner invalid";
    b.textContent = v.errors.join(" ");
  }
}

/* ---------------- Solver Execution ---------------- */

async function previewGeometry() {
  collectConfigFromForm();
  try {
    $("domainMeta").textContent = "Computing fundamental domain...";
    const res = await apiPost("/api/preview-geometry", { config: state.config });
    state.results.hexagons = res.hexagons || [];
    state.results.domain = res.domain || { mode: "empty", polygons: [] };
    resetView(state.domainView);
    drawTopologyGraph();
    drawDomain();
  } catch (err) {
    $("domainMeta").textContent = "Preview failed: " + err.message;
  }
}

async function startRun() {
  collectConfigFromForm();
  try {
    const res = await apiPost("/api/run", { config: state.config });
    state.activeRunId = res.run_id;
    state.logCursor = 0;
    $("consoleLog").textContent = "";
    $("consoleMeta").textContent = `Running in ${res.work_dir}`;
    $("btnRun").classList.add("hidden");
    $("btnCancel").classList.remove("hidden");
    $("runBadge").textContent = "running";
    $("runBadge").classList.remove("hidden");
    switchMainTab("console");
    pollRun();
  } catch (err) {
    alert("Cannot start solver: " + err.message);
  }
}

async function cancelRun() {
  if (!state.activeRunId) return;
  await apiPost(`/api/run/${state.activeRunId}/cancel`, {});
}

async function pollRun() {
  if (!state.activeRunId) return;
  try {
    const snap = await apiGet(`/api/run/${state.activeRunId}?since=${state.logCursor}`);
    if (snap.logs.length > 0) {
      const logEl = $("consoleLog");
      logEl.textContent += snap.logs.join("\n") + "\n";
      logEl.scrollTop = logEl.scrollHeight;
      state.logCursor = snap.total_logs;
    }
    $("consoleMeta").textContent = `Status: ${snap.status} · Elapsed: ${snap.elapsed.toFixed(1)}s · ${snap.work_dir}`;

    if (snap.status === "running" || snap.status === "starting") {
      state.pollTimer = setTimeout(pollRun, 350);
    } else {
      $("btnRun").classList.remove("hidden");
      $("btnCancel").classList.add("hidden");
      $("runBadge").textContent = snap.status;
      if (snap.status === "completed") {
        const res = await apiGet(`/api/run/${state.activeRunId}/results`);
        applyResults(res);
        switchMainTab("spectrum");
      }
    }
  } catch (err) {
    console.error(err);
  }
}

function applyResults(res) {
  state.results = res;
  drawTopologyGraph();
  drawDomain();
  renderEigenvalueTable();
  drawSigPlot();
  renderPsiFileList();
}

/* ---------------- Pants-Gluing Topology SVG ---------------- */

const CUFF_PALETTE = [
  "#60a5fa", "#34d399", "#f472b6", "#fbbf24", "#a78bfa",
  "#22d3ee", "#fb7185", "#4ade80", "#f97316", "#c084fc",
];

function drawTopologyGraph() {
  const svg = $("topologySvg");
  const c = state.config;
  if (!svg || !c) return;
  const g = parseInt(c.genus, 10) || 2;
  const nPants = 2 * g - 2;
  const usesGeneral = Boolean(c.uses_general_mode) || g >= 3 || Number(c.chart_mode) !== 0;
  const pants = usesGeneral ? (c.pants || []) : [[1, 3, 2], [1, 2, 3]];
  const ell = usesGeneral ? (c.ell || []) : [c.ell1, c.ell2, c.ell3];
  const twist = usesGeneral ? (c.twist || []) : [c.t1, c.t2, c.t3];

  const W = 600, H = 460;
  const cx = W / 2, cy = H / 2;
  const R = nPants === 2 ? 125 : Math.min(165, 110 + nPants * 6);

  const nodes = [];
  for (let i = 0; i < nPants; i++) {
    const ang = -Math.PI / 2 + (2 * Math.PI * i) / nPants;
    nodes.push({
      id: i,
      x: cx + R * Math.cos(ang),
      y: cy + R * Math.sin(ang),
    });
  }

  // Group occurrences by cuff ID
  const cuffEdges = new Map();
  pants.forEach((col, pIdx) => {
    (col || []).forEach((cid) => {
      const id = parseInt(cid, 10);
      if (!cuffEdges.has(id)) cuffEdges.set(id, []);
      cuffEdges.get(id).push(pIdx);
    });
  });

  // Track parallel edges between same pair (u, v) to fan them out
  const pairCounts = new Map();
  const svgParts = [];

  cuffEdges.forEach((endpoints, cid) => {
    if (endpoints.length !== 2) return;
    const [u, v] = endpoints;
    const color = CUFF_PALETTE[(cid - 1) % CUFF_PALETTE.length];
    const len = ell[cid - 1] != null ? Number(ell[cid - 1]).toFixed(2) : "?";
    const tw = twist[cid - 1] != null ? Number(twist[cid - 1]).toFixed(2) : "0";
    const label = `c${cid} (${len}, τ=${tw})`;

    if (u === v) {
      // Self-loop (dumbbell handle)
      const n = nodes[u];
      const dx = n.x - cx, dy = n.y - cy;
      const norm = Math.hypot(dx, dy) || 1;
      const ux = dx / norm, uy = dy / norm;
      const px = -uy, py = ux;
      const c1x = n.x + ux * 75 + px * 42;
      const c1y = n.y + uy * 75 + py * 42;
      const c2x = n.x + ux * 75 - px * 42;
      const c2y = n.y + uy * 75 - py * 42;
      const lx = n.x + ux * 68;
      const ly = n.y + uy * 68;
      svgParts.push(`<path d="M ${n.x} ${n.y} C ${c1x} ${c1y}, ${c2x} ${c2y}, ${n.x} ${n.y}" fill="none" stroke="${color}" stroke-width="2.4" opacity="0.9"/>`);
      svgParts.push(`<text x="${lx}" y="${ly}" fill="${color}" font-size="10.5" font-family="monospace" text-anchor="middle">${label}</text>`);
      return;
    }

    const key = u < v ? `${u}-${v}` : `${v}-${u}`;
    const idx = pairCounts.get(key) || 0;
    pairCounts.set(key, idx + 1);

    const n1 = nodes[u], n2 = nodes[v];
    const mx = (n1.x + n2.x) / 2, my = (n1.y + n2.y) / 2;
    const dx = n2.x - n1.x, dy = n2.y - n1.y;
    const dist = Math.hypot(dx, dy) || 1;
    const nx = -dy / dist, ny = dx / dist;
    const offset = idx === 0 ? 0 : (idx % 2 === 1 ? 1 : -1) * Math.ceil(idx / 2) * 44;
    const ctrlX = mx + nx * offset;
    const ctrlY = my + ny * offset;
    const lx = mx + nx * (offset * 0.55 + (offset === 0 ? 10 : 0));
    const ly = my + ny * (offset * 0.55 + (offset === 0 ? -8 : 0));

    svgParts.push(`<path d="M ${n1.x} ${n1.y} Q ${ctrlX} ${ctrlY} ${n2.x} ${n2.y}" fill="none" stroke="${color}" stroke-width="2.2" opacity="0.88"/>`);
    svgParts.push(`<rect x="${lx - 42}" y="${ly - 9}" width="84" height="14" rx="3" fill="#0b0f16" opacity="0.82"/>`);
    svgParts.push(`<text x="${lx}" y="${ly + 1}" fill="${color}" font-size="10" font-family="monospace" text-anchor="middle">${label}</text>`);
  });

  nodes.forEach((n) => {
    svgParts.push(`<circle cx="${n.x}" cy="${n.y}" r="18" fill="#1e293b" stroke="#94a3b8" stroke-width="2"/>`);
    svgParts.push(`<text x="${n.x}" y="${n.y + 4}" fill="#f8fafc" font-size="11.5" font-weight="700" font-family="sans-serif" text-anchor="middle">P${n.id + 1}</text>`);
  });

  svg.innerHTML = svgParts.join("");
}

/* ---------------- Canvas Pan/Zoom & Fundamental Domain ---------------- */

function resetView(view) {
  view.scale = 1;
  view.ox = 0;
  view.oy = 0;
}

function setupCanvasInteractions(canvasId, view, redraw) {
  const canvas = $(canvasId);
  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 1.12 : 1 / 1.12;
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;
    view.ox = mx - (mx - view.ox) * factor;
    view.oy = my - (my - view.oy) * factor;
    view.scale *= factor;
    redraw();
  }, { passive: false });

  canvas.addEventListener("mousedown", (e) => {
    view.dragging = true;
    view.lx = e.clientX;
    view.ly = e.clientY;
  });
  window.addEventListener("mousemove", (e) => {
    if (!view.dragging) return;
    view.ox += e.clientX - view.lx;
    view.oy += e.clientY - view.ly;
    view.lx = e.clientX;
    view.ly = e.clientY;
    redraw();
  });
  window.addEventListener("mouseup", () => {
    view.dragging = false;
  });
}

function fitCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.parentElement.getBoundingClientRect();
  const w = Math.max(200, Math.floor(rect.width));
  const h = Math.max(200, Math.floor(rect.height));
  if (canvas.width !== w * dpr || canvas.height !== h * dpr) {
    canvas.width = w * dpr;
    canvas.height = h * dpr;
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function drawDomain() {
  const canvas = $("domainCanvas");
  const { ctx, w, h } = fitCanvas(canvas);
  ctx.clearRect(0, 0, w, h);

  const proj = $("domainProjSelect").value;
  const polys = state.results.domain?.polygons || [];
  const hexBlocks = state.results.hexagons || [];

  if (polys.length === 0 && hexBlocks.length === 0) {
    ctx.fillStyle = "#64748b";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText('Click "Preview Surface" or run the solver to visualize the fundamental domain.', w / 2, h / 2);
    return;
  }

  $("domainMeta").textContent = `${polys.length} domain polygon(s) · ${hexBlocks.length} hexagon(s) · ${proj === "uhp" ? "Upper Half-Plane" : "Poincaré Disk"}`;

  ctx.save();
  ctx.translate(state.domainView.ox, state.domainView.oy);
  ctx.scale(state.domainView.scale, state.domainView.scale);

  if (proj === "disk") {
    const rad = Math.min(w, h) * 0.42;
    const cx = w / 2, cy = h / 2;
    const toPx = (u, v) => [cx + u * rad, cy - v * rad];

    // Unit disk boundary
    ctx.beginPath();
    ctx.arc(cx, cy, rad, 0, Math.PI * 2);
    ctx.fillStyle = "#0f172a";
    ctx.fill();
    ctx.strokeStyle = "#475569";
    ctx.lineWidth = 1.5 / state.domainView.scale;
    ctx.stroke();

    // Draw polygons
    polys.forEach((poly, pIdx) => {
      const color = CUFF_PALETTE[pIdx % CUFF_PALETTE.length];
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < poly.length; i++) {
        const [x1, y1] = poly[i];
        const [x2, y2] = poly[(i + 1) % poly.length];
        const gPts = uhpGeodesicPoints(x1, y1, x2, y2, 20);
        for (const [gx, gy] of gPts) {
          const [u, v] = uhpToDisk(gx, gy);
          const [px, py] = toPx(u, v);
          if (!started) { ctx.moveTo(px, py); started = true; }
          else ctx.lineTo(px, py);
        }
      }
      ctx.closePath();
      ctx.fillStyle = color + "24";
      ctx.fill();
      ctx.strokeStyle = color;
      ctx.lineWidth = 1.8 / state.domainView.scale;
      ctx.stroke();
    });
  } else {
    // UHP bounding box from polygons
    let xmin = Infinity, xmax = -Infinity, ymin = 0, ymax = 0;
    polys.forEach((poly) => poly.forEach(([x, y]) => {
      if (x < xmin) xmin = x;
      if (x > xmax) xmax = x;
      if (y > ymax) ymax = y;
    }));
    if (!Number.isFinite(xmin)) { xmin = -5; xmax = 5; ymax = 5; }
    const padX = (xmax - xmin) * 0.15 || 1;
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
    ctx.lineWidth = 1.2 / state.domainView.scale;
    ctx.stroke();

    // Hexagon circles (faint)
    hexBlocks.forEach((block) => {
      block.forEach((item) => {
        if (item.r > 0 && item.r < 1e4) {
          const [px, py] = toPx(item.cx, 0);
          ctx.beginPath();
          ctx.arc(px, py, item.r * scale, Math.PI, 0, false);
          ctx.strokeStyle = "rgba(148, 163, 184, 0.25)";
          ctx.lineWidth = 1 / state.domainView.scale;
          ctx.stroke();
        }
      });
    });

    // Domain polygons
    polys.forEach((poly, pIdx) => {
      const color = CUFF_PALETTE[pIdx % CUFF_PALETTE.length];
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < poly.length; i++) {
        const [x1, y1] = poly[i];
        const [x2, y2] = poly[(i + 1) % poly.length];
        const gPts = uhpGeodesicPoints(x1, y1, x2, y2, 20);
        for (const [gx, gy] of gPts) {
          const [px, py] = toPx(gx, gy);
          if (!started) { ctx.moveTo(px, py); started = true; }
          else ctx.lineTo(px, py);
        }
      }
      ctx.closePath();
      ctx.fillStyle = color + "26";
      ctx.fill();
      ctx.strokeStyle = color;
      ctx.lineWidth = 2 / state.domainView.scale;
      ctx.stroke();
    });
  }

  ctx.restore();
}

/* ---------------- Eigenvalue Table & Sigma Plot ---------------- */

function renderEigenvalueTable() {
  const rows = state.results.eigenvalues || [];
  const tbody = $("eigTable").querySelector("tbody");
  tbody.innerHTML = "";

  $("statCount").textContent = rows.length;
  const totalMult = rows.reduce((acc, r) => acc + (r.mult ?? 1), 0);
  $("statMult").textContent = rows.length ? totalMult : 0;

  if (state.results.weyl_check) {
    const m = state.results.weyl_check.match(/Weyl.*?([0-9.]+)\s*$/i);
    $("statWeyl").textContent = m ? m[1] : state.results.weyl_check.replace("Weyl check:", "").trim();
  } else {
    const g = state.config?.genus ?? 2;
    const l0 = state.config?.lam0 ?? 0;
    const l1 = state.config?.lam1 ?? 20;
    $("statWeyl").textContent = ((g - 1) * (l1 - l0)).toFixed(1);
  }

  const errs = rows.map((r) => r.err_primary).filter((x) => x != null && Number.isFinite(x));
  $("statMaxErr").textContent = errs.length ? Math.max(...errs).toExponential(2) : "—";

  if (!rows.length) {
    tbody.innerHTML = '<tr><td colspan="9" class="empty-cell">No eigenvalues detected in this run.</td></tr>';
    return;
  }

  rows.forEach((r) => {
    const tr = document.createElement("tr");
    tr.innerHTML = `
      <td>${r.index}</td>
      <td>${r.lambda.toFixed(10)}</td>
      <td>${r.mult ?? "—"}</td>
      <td>${r.sigma_1 != null ? r.sigma_1.toExponential(2) : "—"}</td>
      <td>${r.err_primary != null ? r.err_primary.toExponential(2) : "—"}</td>
      <td>${r.gap_ratio != null ? r.gap_ratio.toFixed(2) : "—"}</td>
      <td>${r.gram_min != null ? r.gram_min.toFixed(3) : "—"}</td>
      <td>${r.fine_ratio != null ? r.fine_ratio.toFixed(2) : "—"}</td>
      <td><button class="btn btn-xs btn-primary" data-plot-lam="${r.lambda}">Plot ψ</button></td>
    `;
    tbody.appendChild(tr);
  });

  tbody.querySelectorAll("[data-plot-lam]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const lam = parseFloat(btn.dataset.plotLam);
      $("psiLambdaInput").value = lam;
      switchMainTab("eigenfunction");
      computeAndPlotEigenfunction(lam);
    });
  });
}

function exportEigenvaluesCsv() {
  const rows = state.results.eigenvalues || [];
  if (!rows.length) return;
  const header = "index,lambda,mult,sigma_1,err_primary,gap_ratio,gram_min,fine_ratio\n";
  const body = rows.map((r) => [
    r.index, r.lambda, r.mult ?? "", r.sigma_1 ?? "", r.err_primary ?? "",
    r.gap_ratio ?? "", r.gram_min ?? "", r.fine_ratio ?? "",
  ].join(",")).join("\n");
  const blob = new Blob([header + body], { type: "text/csv" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "hypermodes_eigenvalues.csv";
  a.click();
}

function drawSigPlot() {
  const canvas = $("sigCanvas");
  const { ctx, w, h } = fitCanvas(canvas);
  ctx.clearRect(0, 0, w, h);

  const rows = state.results.sig?.rows || [];
  if (!rows.length) {
    ctx.fillStyle = "#64748b";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Run task 1 or 6 to view the σ₁(λ) singular-value scan.", w / 2, h / 2);
    return;
  }

  const pad = { l: 52, r: 16, t: 18, b: 32 };
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;

  const lams = rows.map((r) => r.lambda);
  const s1s = rows.map((r) => Math.max(1e-16, r.sigmas[0] || 1e-16));
  const lmin = Math.min(...lams), lmax = Math.max(...lams);
  const logs = s1s.map((v) => Math.log10(v));
  const ymin = Math.floor(Math.min(...logs, -6));
  const ymax = Math.ceil(Math.max(...logs, 0));

  const xPx = (l) => pad.l + ((l - lmin) / (lmax - lmin || 1)) * pw;
  const yPx = (lg) => pad.t + ((ymax - lg) / (ymax - ymin || 1)) * ph;

  // Grid lines
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.fillStyle = "#94a3b8";
  ctx.font = "10.5px monospace";
  ctx.textAlign = "right";
  for (let y = ymin; y <= ymax; y += 2) {
    const py = yPx(y);
    ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(w - pad.r, py); ctx.stroke();
    ctx.fillText(`1e${y}`, pad.l - 6, py + 3);
  }

  // Eigenvalue vertical markers
  ctx.strokeStyle = "rgba(34, 197, 94, 0.35)";
  (state.results.eigenvalues || []).forEach((ev) => {
    const px = xPx(ev.lambda);
    ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, h - pad.b); ctx.stroke();
  });

  // sig0 line
  const sig0 = state.config?.sig0 ?? 0.1;
  if (sig0 > 0) {
    const py = yPx(Math.log10(sig0));
    ctx.strokeStyle = "rgba(245, 158, 11, 0.65)";
    ctx.setLineDash([4, 4]);
    ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(w - pad.r, py); ctx.stroke();
    ctx.setLineDash([]);
  }

  // Curve
  ctx.beginPath();
  rows.forEach((r, i) => {
    const px = xPx(r.lambda);
    const py = yPx(logs[i]);
    if (i === 0) ctx.moveTo(px, py);
    else ctx.lineTo(px, py);
  });
  ctx.strokeStyle = "#3b82f6";
  ctx.lineWidth = 1.6;
  ctx.stroke();

  // X axis labels
  ctx.fillStyle = "#94a3b8";
  ctx.textAlign = "center";
  for (let k = 0; k <= 5; k++) {
    const lv = lmin + (k / 5) * (lmax - lmin);
    ctx.fillText(lv.toFixed(1), xPx(lv), h - 10);
  }
}

function onSigHover(e) {
  const rows = state.results.sig?.rows || [];
  if (!rows.length) return;
  const rect = $("sigCanvas").getBoundingClientRect();
  const mx = e.clientX - rect.left;
  const padL = 52, padR = 16;
  const pw = rect.width - padL - padR;
  const lmin = rows[0].lambda, lmax = rows[rows.length - 1].lambda;
  const targetL = lmin + ((mx - padL) / (pw || 1)) * (lmax - lmin);
  const best = rows.reduce((a, b) => (Math.abs(b.lambda - targetL) < Math.abs(a.lambda - targetL) ? b : a));
  $("sigHoverInfo").textContent = `λ = ${best.lambda.toFixed(6)} · σ₁ = ${(best.sigmas[0] ?? 0).toExponential(4)}`;
}

/* ---------------- Eigenfunction Plotter (task=5) ---------------- */

async function computeAndPlotEigenfunction(lam) {
  collectConfigFromForm();
  $("psiStatus").textContent = `Running task=5 for λ = ${lam.toFixed(8)}...`;
  try {
    const res = await apiPost("/api/plot-eigenfunction", {
      config: state.config,
      lambda: lam,
      dl: parseFloat($("inpDl").value) || 0.15,
      run_id: state.activeRunId,
    });
    loadPsiData(res, lam);
  } catch (err) {
    $("psiStatus").textContent = `Error: ${err.message}`;
  }
}

function renderPsiFileList() {
  const container = $("psiFileList");
  container.innerHTML = "";
  const list = state.results.psi_list || [];
  list.forEach((item) => {
    const btn = document.createElement("button");
    btn.className = "btn btn-xs btn-secondary";
    btn.textContent = `${item.file} (${item.lambda.toFixed(4)})`;
    btn.addEventListener("click", async () => {
      const q = state.activeRunId
        ? `run_id=${encodeURIComponent(state.activeRunId)}&file=${encodeURIComponent(item.file)}`
        : `dir=${encodeURIComponent(state.results.work_dir)}&file=${encodeURIComponent(item.file)}`;
      const psi = await apiGet(`/api/psi?${q}`);
      loadPsiData(psi, item.lambda);
    });
    container.appendChild(btn);
  });
}

function loadPsiData(psi, lam) {
  state.psi = psi;
  state.psiMode = 0;
  const sel = $("psiModeSelect");
  sel.innerHTML = "";
  for (let m = 0; m < (psi.n_modes || 1); m++) {
    const opt = document.createElement("option");
    opt.value = m;
    opt.textContent = `Mode ${m + 1}`;
    sel.appendChild(opt);
  }
  $("psiStatus").textContent = `λ = ${Number(lam).toFixed(8)} · ${psi.n_points} grid points · ${psi.n_modes} mode(s)`;
  resetView(state.psiView);
  drawPsi();
}

function colormapColor(t, cmap) {
  // t in [0, 1]
  t = Math.max(0, Math.min(1, t));
  if (cmap === "rdbu") {
    // Blue (0) -> White (0.5) -> Red (1)
    if (t < 0.5) {
      const s = t * 2;
      return [Math.round(33 + s * 222), Math.round(102 + s * 153), Math.round(172 + s * 83)];
    }
    const s = (t - 0.5) * 2;
    return [Math.round(255 - s * 77), Math.round(255 - s * 231), Math.round(255 - s * 212)];
  }
  if (cmap === "plasma") {
    const r = Math.round(255 * Math.min(1, 0.05 + 1.15 * t));
    const g = Math.round(255 * Math.pow(t, 1.8));
    const b = Math.round(255 * (0.55 - 0.5 * Math.abs(t - 0.35)));
    return [r, Math.max(0, g), Math.max(0, b)];
  }
  // Viridis-like
  const r = Math.round(255 * Math.max(0, Math.min(1, -0.3 + 1.3 * t)));
  const g = Math.round(255 * Math.sin(t * Math.PI * 0.85));
  const b = Math.round(255 * (0.55 - 0.45 * t));
  return [r, g, b];
}

function drawPsi() {
  const canvas = $("psiCanvas");
  const { ctx, w, h } = fitCanvas(canvas);
  ctx.clearRect(0, 0, w, h);

  const psi = state.psi;
  if (!psi || !psi.n_points) {
    ctx.fillStyle = "#64748b";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText('Select an eigenvalue in "Eigenvalues & Spectrum" and click "Plot ψ".', w / 2, h / 2);
    return;
  }

  const vals = psi.values[state.psiMode] || [];
  const maxAbs = psi.mode_stats[state.psiMode]?.max_abs || 1.0;
  const cmap = $("psiCmapSelect").value;
  const proj = $("psiProjSelect").value;
  const showNodal = $("psiNodalToggle").checked;
  const showDomain = $("psiDomainToggle").checked;

  ctx.save();
  ctx.translate(state.psiView.ox, state.psiView.oy);
  ctx.scale(state.psiView.scale, state.psiView.scale);

  const dx = psi.dx || 0.1;
  const dy = psi.dy || dx;

  if (proj === "disk") {
    const rad = Math.min(w, h) * 0.42;
    const cx = w / 2, cy = h / 2;
    const toPx = (u, v) => [cx + u * rad, cy - v * rad];

    ctx.beginPath();
    ctx.arc(cx, cy, rad, 0, Math.PI * 2);
    ctx.fillStyle = "#0b1120";
    ctx.fill();

    for (let i = 0; i < psi.n_points; i++) {
      const val = vals[i];
      if (val === 0) continue;
      const x = psi.x[i], y = psi.y[i];
      const t = cmap === "rdbu" ? 0.5 + 0.5 * (val / maxAbs) : Math.abs(val) / maxAbs;
      const [r, g, b] = colormapColor(t, cmap);
      ctx.fillStyle = `rgb(${r},${g},${b})`;

      const corners = [
        uhpToDisk(x - dx / 2, Math.max(1e-4, y - dy / 2)),
        uhpToDisk(x + dx / 2, Math.max(1e-4, y - dy / 2)),
        uhpToDisk(x + dx / 2, y + dy / 2),
        uhpToDisk(x - dx / 2, y + dy / 2),
      ].map(([u, v]) => toPx(u, v));

      ctx.beginPath();
      ctx.moveTo(corners[0][0], corners[0][1]);
      ctx.lineTo(corners[1][0], corners[1][1]);
      ctx.lineTo(corners[2][0], corners[2][1]);
      ctx.lineTo(corners[3][0], corners[3][1]);
      ctx.closePath();
      ctx.fill();
    }

    if (showDomain) {
      const polys = psi.domain?.polygons || state.results.domain?.polygons || [];
      polys.forEach((poly) => {
        ctx.beginPath();
        let started = false;
        for (let i = 0; i < poly.length; i++) {
          const [x1, y1] = poly[i];
          const [x2, y2] = poly[(i + 1) % poly.length];
          for (const [gx, gy] of uhpGeodesicPoints(x1, y1, x2, y2, 20)) {
            const [u, v] = uhpToDisk(gx, gy);
            const [px, py] = toPx(u, v);
            if (!started) { ctx.moveTo(px, py); started = true; }
            else ctx.lineTo(px, py);
          }
        }
        ctx.closePath();
        ctx.strokeStyle = "rgba(255,255,255,0.75)";
        ctx.lineWidth = 1.6 / state.psiView.scale;
        ctx.stroke();
      });
    }
  } else {
    const { xmin, xmax, ymax } = psi.bounds;
    const spanX = (xmax - xmin) + dx;
    const spanY = ymax + dy;
    const scale = Math.min((w - 50) / spanX, (h - 50) / spanY);
    const ox = (w - spanX * scale) / 2 - (xmin - dx / 2) * scale;
    const oy = h - 25;
    const toPx = (x, y) => [ox + x * scale, oy - y * scale];

    const cellW = dx * scale + 0.6;
    const cellH = dy * scale + 0.6;

    // Build lookup for nodal lines
    const gridMap = showNodal ? new Map() : null;

    for (let i = 0; i < psi.n_points; i++) {
      const val = vals[i];
      if (val === 0) continue;
      const x = psi.x[i], y = psi.y[i];
      if (gridMap) gridMap.set(`${Math.round(x / dx)},${Math.round(y / dy)}`, val);
      const t = cmap === "rdbu" ? 0.5 + 0.5 * (val / maxAbs) : Math.abs(val) / maxAbs;
      const [r, g, b] = colormapColor(t, cmap);
      const [px, py] = toPx(x - dx / 2, y + dy / 2);
      ctx.fillStyle = `rgb(${r},${g},${b})`;
      ctx.fillRect(px, py, cellW, cellH);
    }

    if (showNodal && gridMap) {
      ctx.fillStyle = "rgba(15, 23, 42, 0.9)";
      for (let i = 0; i < psi.n_points; i++) {
        const val = vals[i];
        if (val === 0) continue;
        const ix = Math.round(psi.x[i] / dx);
        const iy = Math.round(psi.y[i] / dy);
        const right = gridMap.get(`${ix + 1},${iy}`);
        const up = gridMap.get(`${ix},${iy + 1}`);
        if ((right !== undefined && right !== 0 && val * right < 0) ||
            (up !== undefined && up !== 0 && val * up < 0)) {
          const [px, py] = toPx(psi.x[i], psi.y[i]);
          ctx.fillRect(px - 1, py - 1, 2.2, 2.2);
        }
      }
    }

    if (showDomain) {
      const polys = psi.domain?.polygons || state.results.domain?.polygons || [];
      polys.forEach((poly) => {
        ctx.beginPath();
        let started = false;
        for (let i = 0; i < poly.length; i++) {
          const [x1, y1] = poly[i];
          const [x2, y2] = poly[(i + 1) % poly.length];
          for (const [gx, gy] of uhpGeodesicPoints(x1, y1, x2, y2, 20)) {
            const [px, py] = toPx(gx, gy);
            if (!started) { ctx.moveTo(px, py); started = true; }
            else ctx.lineTo(px, py);
          }
        }
        ctx.closePath();
        ctx.strokeStyle = "rgba(255,255,255,0.75)";
        ctx.lineWidth = 1.6 / state.psiView.scale;
        ctx.stroke();
      });
    }
  }

  ctx.restore();
  drawColorbar(cmap, maxAbs);
}

function drawColorbar(cmap, maxAbs) {
  const cb = $("psiColorbar");
  const ctx = cb.getContext("2d");
  const w = cb.width, h = cb.height;
  ctx.clearRect(0, 0, w, h);

  const barX = 6, barW = 16, barY = 14, barH = h - 28;
  for (let y = 0; y < barH; y++) {
    const t = 1 - y / barH;
    const [r, g, b] = colormapColor(t, cmap);
    ctx.fillStyle = `rgb(${r},${g},${b})`;
    ctx.fillRect(barX, barY + y, barW, 1);
  }
  ctx.strokeStyle = "#475569";
  ctx.strokeRect(barX, barY, barW, barH);

  ctx.fillStyle = "#cbd5e1";
  ctx.font = "10px monospace";
  ctx.textAlign = "left";
  ctx.fillText(`+${maxAbs.toFixed(2)}`, 26, barY + 6);
  ctx.fillText(cmap === "rdbu" ? "0.00" : `${(maxAbs / 2).toFixed(2)}`, 26, barY + barH / 2 + 3);
  ctx.fillText(cmap === "rdbu" ? `-${maxAbs.toFixed(2)}` : "0.00", 26, barY + barH);
}

function onPsiHover(e) {
  const psi = state.psi;
  if (!psi || !psi.n_points || $("psiProjSelect").value !== "uhp") return;
  const canvas = $("psiCanvas");
  const rect = canvas.getBoundingClientRect();
  const mx = (e.clientX - rect.left - state.psiView.ox) / state.psiView.scale;
  const my = (e.clientY - rect.top - state.psiView.oy) / state.psiView.scale;

  const dx = psi.dx || 0.1, dy = psi.dy || dx;
  const { xmin, xmax, ymax } = psi.bounds;
  const spanX = (xmax - xmin) + dx;
  const spanY = ymax + dy;
  const scale = Math.min((rect.width - 50) / spanX, (rect.height - 50) / spanY);
  const ox = (rect.width - spanX * scale) / 2 - (xmin - dx / 2) * scale;
  const oy = rect.height - 25;

  const x = (mx - ox) / scale;
  const y = (oy - my) / scale;
  // Find nearest grid point
  let bestIdx = -1, bestD2 = Infinity;
  for (let i = 0; i < psi.n_points; i++) {
    const d2 = (psi.x[i] - x) ** 2 + (psi.y[i] - y) ** 2;
    if (d2 < bestD2) { bestD2 = d2; bestIdx = i; }
  }
  if (bestIdx >= 0 && bestD2 < (dx * dx + dy * dy)) {
    const val = psi.values[state.psiMode][bestIdx];
    $("psiHoverReadout").innerHTML = `<div>x: ${psi.x[bestIdx].toFixed(3)}</div><div>y: ${psi.y[bestIdx].toFixed(3)}</div><div>ψ: ${val.toExponential(3)}</div>`;
  }
}

function exportCanvasPng(canvasId, filename) {
  const canvas = $(canvasId);
  const a = document.createElement("a");
  a.href = canvas.toDataURL("image/png");
  a.download = filename;
  a.click();
}

init();
