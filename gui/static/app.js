/* Hypermodes GUI Client v2 */

const state = {
  config: null,
  surfaceModel: null,
  validation: { valid: true, errors: [], warnings: [] },
  activeRunId: null,
  activeWorkDir: null,
  eventSource: null,
  consoleEvents: [],
  consoleFilter: "all",
  stderrCount: 0,
  results: {
    hexagons: [],
    domain: { mode: "empty", polygons: [] },
    sig: { headers: [], rows: [] },
    eigenvalues: [],
    psi_list: [],
    evec_files: [],
    weyl_check: null,
    warnings: [],
    work_dir: null,
  },
  psi: null,
  psiMode: 0,
  psiRecenter: { u: 0, v: 0 },
  domainView: { scale: 1, ox: 0, oy: 0, dragging: false, lx: 0, ly: 0 },
  psiView: { scale: 1, ox: 0, oy: 0, dragging: false, lx: 0, ly: 0 },
  sigWindow: { lmin: null, lmax: null, dragging: false, dragStartX: 0, dragCurX: 0, hoverLam: null, hoverSig: null },
  hoverHighlight: null, // { type: "cuff"|"pants", id: number }
  browsePath: "",
  referenceSpectra: [],
  detResult: null,
};

const $ = (id) => document.getElementById(id);

function parseFloatOrNull(val) {
  if (val == null) return null;
  const s = String(val).trim();
  if (s === "") return null;
  const n = Number(s);
  return Number.isFinite(n) ? n : null;
}

function parseIntOrNull(val) {
  if (val == null) return null;
  const s = String(val).trim();
  if (s === "") return null;
  const n = parseInt(s, 10);
  return Number.isFinite(n) ? n : null;
}

function showToast(message, kind = "info", durationMs = 3600) {
  const box = $("toastContainer");
  if (!box) return;
  const el = document.createElement("div");
  el.className = `toast ${kind}`;
  el.textContent = message;
  box.appendChild(el);
  setTimeout(() => {
    el.style.opacity = "0";
    el.style.transition = "opacity 0.25s";
    setTimeout(() => el.remove(), 260);
  }, durationMs);
}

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

/* ---------------- Initialization ---------------- */

async function init() {
  setupTabs();
  setupLayoutErgonomics();
  setupControls();
  setupCanvasInteractions("domainCanvas", state.domainView, () => drawDomain());
  setupCanvasInteractions("psiCanvas", state.psiView, (interactive) => drawPsi(interactive));

  try {
    const status = await apiGet("/api/status");
    const pill = $("binaryStatus");
    if (status.binary_found) {
      pill.textContent = `ready (${status.cpu_count || 1} cores)`;
      pill.classList.add("ok");
    } else {
      pill.textContent = "binary missing (run make)";
      pill.classList.add("err");
    }
    state.browsePath = status.repo_root || "";
    state.referenceSpectra = status.reference_spectra || [];
    populateReferenceSpectraSelect();

    const sel = $("exampleSelect");
    for (const ex of status.examples || []) {
      const opt = document.createElement("option");
      opt.value = ex.name;
      opt.textContent = `g=${ex.genus} · ${ex.name}`;
      opt.title = ex.description;
      sel.appendChild(opt);
    }

    const defaultEx = (status.examples || []).find((e) => e.name === "klein_quartic_input.dat")
      || (status.examples || []).find((e) => e.name === "bolza_input.dat")
      || (status.examples || [])[0];
    if (defaultEx) {
      sel.value = defaultEx.name;
      await loadExample(defaultEx.name);
    }
  } catch (err) {
    showToast(`Failed to connect to GUI server: ${err.message}`, "err", 6000);
  }
}

/* ---------------- Tabs, Sidebar Collapse/Resize & Expandable Cards ---------------- */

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

  document.querySelectorAll("[data-modal-tab]").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("[data-modal-tab]").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".modal-pane").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      const paneId = btn.dataset.modalTab === "runs" ? "modalTabRuns" : "modalTabBrowse";
      $(paneId).classList.add("active");
      if (btn.dataset.modalTab === "browse") {
        browseDirectories($("loadDirInput").value.trim() || state.browsePath);
      }
    });
  });
}

function setupLayoutErgonomics() {
  const toggleSidebar = () => {
    $("workspace").classList.toggle("sidebar-collapsed");
    requestAnimationFrame(() => redrawActiveVisuals());
  };
  $("btnToggleSidebar").addEventListener("click", toggleSidebar);

  // Keyboard shortcuts: Ctrl/Cmd+B toggles sidebar, Esc closes modal or expanded card
  window.addEventListener("keydown", (e) => {
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "b") {
      e.preventDefault();
      toggleSidebar();
    } else if (e.key === "Escape") {
      $("loadDirModal").classList.add("hidden");
      const expanded = document.querySelector(".viz-card.expanded");
      if (expanded) {
        expanded.classList.remove("expanded");
        requestAnimationFrame(() => redrawActiveVisuals());
      }
    }
  });

  // Resizable sidebar drag handle
  const resizer = $("sidebarResizer");
  let resizing = false;
  resizer.addEventListener("mousedown", (e) => {
    e.preventDefault();
    resizing = true;
    resizer.classList.add("dragging");
  });
  window.addEventListener("mousemove", (e) => {
    if (!resizing) return;
    const clamped = Math.max(260, Math.min(540, e.clientX));
    document.documentElement.style.setProperty("--sidebar-width", `${clamped}px`);
  });
  window.addEventListener("mouseup", () => {
    if (!resizing) return;
    resizing = false;
    resizer.classList.remove("dragging");
    redrawActiveVisuals();
  });

  // Expand/restore buttons on every visualization card
  document.querySelectorAll(".btn-expand").forEach((btn) => {
    btn.addEventListener("click", () => {
      const card = $(btn.dataset.expand);
      if (!card) return;
      card.classList.toggle("expanded");
      btn.textContent = card.classList.contains("expanded") ? "✕" : "⤢";
      requestAnimationFrame(() => redrawActiveVisuals());
    });
  });
}

function redrawActiveVisuals() {
  drawTopologyGraph();
  drawDomain();
  drawSigPlot();
  drawDetPlot();
  drawPsi(false);
}

function switchMainTab(name) {
  document.querySelectorAll("[data-main-tab]").forEach((b) => {
    b.classList.toggle("active", b.dataset.mainTab === name);
  });
  const map = {
    surface: "tabSurface",
    spectrum: "tabSpectrum",
    determinant: "tabDeterminant",
    eigenfunction: "tabEigenfunction",
    console: "tabConsole",
  };
  Object.entries(map).forEach(([k, id]) => {
    $(id).classList.toggle("active", k === name);
  });
  requestAnimationFrame(() => {
    if (name === "surface") {
      drawTopologyGraph();
      drawDomain();
    } else if (name === "spectrum") {
      drawSigPlot();
    } else if (name === "determinant") {
      syncDetDefaultsFromSurface();
      drawDetPlot();
    } else if (name === "eigenfunction") {
      drawPsi(false);
    }
  });
}

/* ---------------- Controls Wiring ---------------- */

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
      state.surfaceModel = res.surface_model || null;
      $("rawNamelist").value = text;
      updateCliPreview(res.cli_preview);
      renderFormFromConfig();
      renderSurfaceVisuals();
      showToast(`Imported ${file.name}`, "ok");
    } catch (err) {
      showToast(`Failed to parse .dat: ${err.message}`, "err", 5000);
    }
    e.target.value = "";
  });

  $("btnExportDat").addEventListener("click", async () => {
    try {
      collectConfigFromForm();
      const res = await apiPost("/api/format-namelist", { config: state.config });
      const blob = new Blob([res.raw_text], { type: "text/plain" });
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = `hypermodes_g${state.config.genus}.dat`;
      a.click();
      showToast("Exported input namelist.", "ok");
    } catch (err) {
      showToast(`Export error: ${err.message}`, "err");
    }
  });

  // Runs / Directory Modal
  $("btnLoadDir").addEventListener("click", openLoadDirModal);
  $("btnCancelLoadDir").addEventListener("click", () => $("loadDirModal").classList.add("hidden"));
  $("btnCloseLoadDir").addEventListener("click", () => $("loadDirModal").classList.add("hidden"));
  $("btnBrowseGo").addEventListener("click", () => browseDirectories($("loadDirInput").value.trim()));
  $("btnBrowseUp").addEventListener("click", () => {
    const up = $("btnBrowseUp").dataset.parent;
    if (up) browseDirectories(up);
  });
  $("btnConfirmLoadDir").addEventListener("click", () => {
    const dir = $("loadDirInput").value.trim();
    if (!dir) {
      showToast("Select a run or enter a directory path.", "warn");
      return;
    }
    loadDirectory(dir);
  });

  $("btnRun").addEventListener("click", startRun);
  $("btnCancel").addEventListener("click", cancelRun);

  $("btnCopyCli").addEventListener("click", () => {
    const txt = $("cliPreviewText").textContent;
    if (navigator.clipboard) {
      navigator.clipboard.writeText(txt).then(() => showToast("CLI command copied!", "ok"));
    }
  });

  $("btnApplyRaw").addEventListener("click", async () => {
    try {
      const res = await apiPost("/api/parse-namelist", { raw_text: $("rawNamelist").value });
      state.config = res.config;
      state.validation = res.validation;
      state.surfaceModel = res.surface_model || null;
      updateCliPreview(res.cli_preview);
      renderFormFromConfig();
      renderSurfaceVisuals();
      showToast("Applied raw &input to form.", "ok");
    } catch (err) {
      showToast(`Namelist parse error: ${err.message}`, "err", 5000);
    }
  });
  $("btnRefreshRaw").addEventListener("click", syncFormToRaw);

  $("btnAutoTargetErr").addEventListener("click", () => {
    const te = $("inpTargetErr").value.trim();
    if (!te) $("inpTargetErr").value = "1e-8";
    ["inpN", "inpNb1", "inpNr", "inpDlam1", "inpNbi", "inpRtol", "inpAtol"].forEach((id) => {
      $(id).value = "";
    });
    collectConfigFromForm();
    refreshValidationAndModel();
    showToast("Cleared manual discretization fields — target_err will auto-select them.", "ok");
  });

  $("inpGenus").addEventListener("change", onGenusOrModeChange);
  $("inpChartMode").addEventListener("change", onGenusOrModeChange);
  $("inpSvdMode").addEventListener("change", onGenusOrModeChange);
  $("btnAutoGraph").addEventListener("click", generateAutoGraph);

  [
    "inpTask", "inpEll1", "inpEll2", "inpEll3", "inpT1", "inpT2", "inpT3",
    "inpLam0", "inpLam1", "inpTargetErr", "inpN", "inpNb1", "inpNr", "inpNsig",
    "inpSig0", "inpDlam1", "inpDlam2", "inpNbi", "inpDl", "inpRtol", "inpAtol",
    "inpBisec", "inpTans", "inpRc", "inpThreads", "inpOuf", "inpOuf2", "inpOuf3", "inpOuf4",
  ].forEach((id) => {
    $(id).addEventListener("change", () => {
      collectConfigFromForm();
      updateAccordionSummaries();
      refreshValidationAndModel();
    });
  });

  // Surface / Topology Controls
  $("topoLayoutSelect").addEventListener("change", () => drawTopologyGraph());
  $("topoShowCharts").addEventListener("change", () => drawTopologyGraph());
  $("topoShowLabels").addEventListener("change", () => drawTopologyGraph());
  $("btnResetTopoView").addEventListener("click", () => {
    window.HyperTopology.resetTopoView($("topologySvg"));
    drawTopologyGraph();
  });

  $("domainProjSelect").addEventListener("change", () => {
    resetView(state.domainView);
    drawDomain();
  });
  $("domainShowLabels").addEventListener("change", () => drawDomain());
  $("domainTileToggle").addEventListener("change", () => drawDomain());
  $("btnResetDomainZoom").addEventListener("click", () => {
    resetView(state.domainView);
    drawDomain();
  });
  $("btnExportDomainPng").addEventListener("click", () => exportCanvasPng("domainCanvas", "fundamental_domain.png"));

  // Spectrum Controls
  $("btnJumpDeterminant").addEventListener("click", () => {
    $("detSourceSelect").value = state.activeWorkDir ? "run" : "table";
    syncDetDefaultsFromSurface();
    switchMainTab("determinant");
    calculateSpectralDeterminant();
  });
  $("btnExportCsv").addEventListener("click", exportEigenvaluesCsv);
  $("btnExportSigPng").addEventListener("click", () => exportCanvasPng("sigCanvas", "sigma_scan.png"));
  $("sigLamMin").addEventListener("change", applySigInputs);
  $("sigLamMax").addEventListener("change", applySigInputs);
  $("btnResetSigZoom").addEventListener("click", resetSigWindow);
  setupSigCanvasInteractions();

  // Spectral Determinant Controls
  $("detSourceSelect").addEventListener("change", onDetSourceChange);
  $("btnUseMinCuff").addEventListener("click", () => {
    const minL = state.surfaceModel?.min_cuff;
    if (minL != null && Number.isFinite(minL)) {
      $("detSystole").value = minL.toFixed(6);
      updateDetCliPreview();
    } else {
      showToast("No valid surface model loaded.", "warn");
    }
  });
  [
    "detGenus", "detT0Min", "detT0Max", "detT0", "detSigTol",
    "detGapMin", "detSystole", "detTailCorrect",
  ].forEach((id) => {
    $(id).addEventListener("change", updateDetCliPreview);
  });
  $("btnCalcDet").addEventListener("click", calculateSpectralDeterminant);
  $("btnCopyDetCli").addEventListener("click", () => {
    const txt = $("detCliPreview").textContent;
    if (navigator.clipboard) {
      navigator.clipboard.writeText(txt).then(() => showToast("Spectral determinant command copied!", "ok"));
    }
  });
  $("btnExportDetPng").addEventListener("click", () => exportCanvasPng("detCanvas", "spectral_determinant.png"));
  $("detCanvas").addEventListener("mousemove", onDetHover);

  // Eigenfunction Plotter Controls
  $("btnPlotPsiLambda").addEventListener("click", () => {
    const lam = parseFloatOrNull($("psiLambdaInput").value);
    if (lam === null) {
      showToast("Enter a valid numeric eigenvalue λ.", "warn");
      return;
    }
    computeAndPlotEigenfunction(lam);
  });

  $("psiModeSelect").addEventListener("change", (e) => {
    state.psiMode = parseInt(e.target.value, 10) || 0;
    drawPsi(false);
  });
  $("psiProjSelect").addEventListener("change", () => {
    resetView(state.psiView);
    state.psiRecenter = { u: 0, v: 0 };
    drawPsi(false);
  });
  $("psiCmapSelect").addEventListener("change", () => drawPsi(false));
  $("psiNodalToggle").addEventListener("change", () => drawPsi(false));
  $("psiDomainToggle").addEventListener("change", () => drawPsi(false));
  $("psiTilingToggle").addEventListener("change", () => drawPsi(false));
  $("btnResetPsiZoom").addEventListener("click", () => {
    resetView(state.psiView);
    state.psiRecenter = { u: 0, v: 0 };
    drawPsi(false);
  });
  $("btnExportPsiPng").addEventListener("click", () => exportCanvasPng("psiCanvas", "eigenfunction.png"));

  $("psiCanvas").addEventListener("mousemove", onPsiHover);
  $("psiCanvas").addEventListener("dblclick", onPsiDoubleClick);

  // Console Controls
  $("btnFilterAll").addEventListener("click", () => setConsoleFilter("all"));
  $("btnFilterStderr").addEventListener("click", () => setConsoleFilter("stderr"));
  $("btnCopyConsole").addEventListener("click", () => {
    const txt = state.consoleEvents.map((e) => e.text).join("\n");
    if (navigator.clipboard) {
      navigator.clipboard.writeText(txt).then(() => showToast("Console log copied!", "ok"));
    }
  });
  $("btnClearConsole").addEventListener("click", () => {
    state.consoleEvents = [];
    state.stderrCount = 0;
    renderConsoleLog();
  });

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => redrawActiveVisuals(), 80);
  });
}

/* ---------------- Config, Validation & Surface Model Sync ---------------- */

async function loadExample(name) {
  try {
    const res = await apiGet(`/api/example?name=${encodeURIComponent(name)}`);
    state.config = res.config;
    state.validation = res.validation;
    state.surfaceModel = res.surface_model || null;
    $("rawNamelist").value = res.raw_text;
    updateCliPreview(res.cli_preview);
    renderFormFromConfig();
    resetView(state.domainView);
    window.HyperTopology.resetTopoView($("topologySvg"));
    renderSurfaceVisuals();
  } catch (err) {
    showToast(`Failed to load example: ${err.message}`, "err");
  }
}

function updateCliPreview(preview) {
  if (preview) $("cliPreviewText").textContent = preview;
}

function updateAccordionSummaries() {
  const c = state.config;
  if (!c) return;
  const modeNames = { 0: "Legacy", 1: "Opt A", 2: "Opt B" };
  $("accSurfaceSummary").textContent = `g=${c.genus} · ${modeNames[c.chart_mode] || "Opt B"}`;
  $("accTaskSummary").textContent = `task=${c.task} · [${c.lam0}, ${c.lam1}]`;
  $("accDiscSummary").textContent = c.target_err != null && c.N == null
    ? `auto (${c.target_err})`
    : `N=${c.N ?? "auto"}, nb1=${c.nb1 ?? "auto"}`;

  const isStateful = [2, 3, 4, 5].includes(Number(c.task));
  $("statefulTaskHint").classList.toggle("hidden", !isStateful);
  $("activeWorkDirHint").textContent = state.activeWorkDir || "none (run task 1/6 or load dir first)";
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
  $("inpN").value = c.N != null ? c.N : "";
  $("inpNb1").value = c.nb1 != null ? c.nb1 : "";
  $("inpNr").value = c.nr != null ? c.nr : "";
  $("inpNsig").value = c.nsig ?? 6;
  $("inpSig0").value = c.sig0 ?? 0.1;
  $("inpDlam1").value = c.dlam1 != null ? c.dlam1 : "";
  $("inpDlam2").value = c.dlam2 ?? 0.2;
  $("inpNbi").value = c.nbi != null ? c.nbi : "";
  $("inpDl").value = c.dl ?? 0.15;
  $("inpRtol").value = c.rtol != null ? c.rtol : "";
  $("inpAtol").value = c.atol != null ? c.atol : "";
  $("inpBisec").checked = Boolean(c.bisec);
  $("inpTans").checked = Boolean(c.tans);

  $("inpRc").value = c.rc != null ? c.rc : "";
  $("inpThreads").value = c.omp_threads != null ? c.omp_threads : "";
  $("inpOuf").value = c.ouf ?? "sig";
  $("inpOuf2").value = c.ouf2 ?? "eig";
  $("inpOuf3").value = c.ouf3 ?? "eig2";
  $("inpOuf4").value = c.ouf4 ?? "error_estimates";

  const general = Boolean(c.uses_general_mode) || c.genus !== 2 || Number(c.chart_mode) !== 0 || Number(c.svd_mode) !== 0;
  $("legacySection").classList.toggle("hidden", general);
  $("generalSection").classList.toggle("hidden", !general);

  renderCuffAndPantsTables();
  renderValidationBanner();
  updateAccordionSummaries();
}

function renderCuffAndPantsTables() {
  const c = state.config;
  const g = parseInt(c.genus, 10) || 2;
  const nCuffs = 3 * g - 3;
  const nPants = 2 * g - 2;

  c.ell = c.ell || [];
  c.twist = c.twist || [];
  c.pants = c.pants || [];
  while (c.ell.length < nCuffs) c.ell.push(3.5);
  while (c.twist.length < nCuffs) c.twist.push(0.0);
  while (c.pants.length < nPants) c.pants.push([1, 2, 3]);

  const cuffBody = $("cuffTable").querySelector("tbody");
  cuffBody.innerHTML = "";
  for (let i = 0; i < nCuffs; i++) {
    const tr = document.createElement("tr");
    tr.dataset.cuffRow = i + 1;
    tr.innerHTML = `
      <td>c${i + 1}</td>
      <td><input type="number" step="any" min="0.01" data-cuff-ell="${i}" value="${c.ell[i]}" /></td>
      <td><input type="number" step="0.05" data-cuff-twist="${i}" value="${c.twist[i]}" /></td>
    `;
    tr.addEventListener("mouseenter", () => setHoverHighlight({ type: "cuff", id: i + 1 }));
    tr.addEventListener("mouseleave", () => setHoverHighlight(null));
    cuffBody.appendChild(tr);
  }

  const pantsBody = $("pantsTable").querySelector("tbody");
  pantsBody.innerHTML = "";
  for (let p = 0; p < nPants; p++) {
    const col = c.pants[p] || [1, 2, 3];
    const tr = document.createElement("tr");
    tr.dataset.pantsRow = p;
    tr.innerHTML = `
      <td>P${p + 1}</td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},0" value="${col[0]}" /></td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},1" value="${col[1]}" /></td>
      <td><input type="number" min="1" max="${nCuffs}" step="1" data-pants="${p},2" value="${col[2]}" /></td>
    `;
    tr.addEventListener("mouseenter", () => setHoverHighlight({ type: "pants", id: p }));
    tr.addEventListener("mouseleave", () => setHoverHighlight(null));
    pantsBody.appendChild(tr);
  }

  const onTableChange = () => {
    collectConfigFromForm();
    refreshValidationAndModel();
  };
  cuffBody.querySelectorAll("input").forEach((inp) => inp.addEventListener("change", onTableChange));
  pantsBody.querySelectorAll("input").forEach((inp) => inp.addEventListener("change", onTableChange));
}

function collectConfigFromForm() {
  const c = state.config || {};
  c.genus = parseIntOrNull($("inpGenus").value) ?? 2;
  c.chart_mode = parseIntOrNull($("inpChartMode").value) ?? 0;
  c.svd_mode = parseIntOrNull($("inpSvdMode").value) ?? 0;
  c.task = parseIntOrNull($("inpTask").value) ?? 6;

  c.ell1 = parseFloatOrNull($("inpEll1").value) ?? 3.5;
  c.ell2 = parseFloatOrNull($("inpEll2").value) ?? 3.5;
  c.ell3 = parseFloatOrNull($("inpEll3").value) ?? 3.5;
  c.t1 = parseFloatOrNull($("inpT1").value) ?? 0.0;
  c.t2 = parseFloatOrNull($("inpT2").value) ?? 0.0;
  c.t3 = parseFloatOrNull($("inpT3").value) ?? 0.0;

  const nCuffs = 3 * c.genus - 3;
  const nPants = 2 * c.genus - 2;
  c.ell = c.ell || [];
  c.twist = c.twist || [];
  c.pants = c.pants || [];

  $("cuffTable").querySelectorAll("[data-cuff-ell]").forEach((inp) => {
    const idx = parseInt(inp.dataset.cuffEll, 10);
    c.ell[idx] = parseFloatOrNull(inp.value) ?? 3.5;
  });
  $("cuffTable").querySelectorAll("[data-cuff-twist]").forEach((inp) => {
    const idx = parseInt(inp.dataset.cuffTwist, 10);
    c.twist[idx] = parseFloatOrNull(inp.value) ?? 0.0;
  });
  $("pantsTable").querySelectorAll("[data-pants]").forEach((inp) => {
    const [p, k] = inp.dataset.pants.split(",").map((x) => parseInt(x, 10));
    if (!c.pants[p]) c.pants[p] = [1, 2, 3];
    c.pants[p][k] = parseIntOrNull(inp.value) ?? 1;
  });
  c.ell = c.ell.slice(0, nCuffs);
  c.twist = c.twist.slice(0, nCuffs);
  c.pants = c.pants.slice(0, nPants);

  c.lam0 = parseFloatOrNull($("inpLam0").value) ?? 0.0;
  c.lam1 = parseFloatOrNull($("inpLam1").value) ?? 20.0;
  c.target_err = parseFloatOrNull($("inpTargetErr").value);
  c.N = parseIntOrNull($("inpN").value);
  c.nb1 = parseIntOrNull($("inpNb1").value);
  c.nr = parseIntOrNull($("inpNr").value);
  c.nsig = parseIntOrNull($("inpNsig").value) ?? 6;
  c.sig0 = parseFloatOrNull($("inpSig0").value) ?? 0.1;
  c.dlam1 = parseFloatOrNull($("inpDlam1").value);
  c.dlam2 = parseFloatOrNull($("inpDlam2").value) ?? 0.2;
  c.nbi = parseIntOrNull($("inpNbi").value);
  c.dl = parseFloatOrNull($("inpDl").value) ?? 0.15;
  c.rtol = parseFloatOrNull($("inpRtol").value);
  c.atol = parseFloatOrNull($("inpAtol").value);
  c.bisec = $("inpBisec").checked;
  c.tans = $("inpTans").checked;

  c.rc = parseFloatOrNull($("inpRc").value);
  c.omp_threads = parseIntOrNull($("inpThreads").value);
  c.ouf = $("inpOuf").value.trim() || "sig";
  c.ouf2 = $("inpOuf2").value.trim() || "eig";
  c.ouf3 = $("inpOuf3").value.trim() || "eig2";
  c.ouf4 = $("inpOuf4").value.trim() || "error_estimates";

  c.uses_general_mode = c.genus !== 2 || c.chart_mode !== 0 || c.svd_mode !== 0;
  state.config = c;
}

function onGenusOrModeChange() {
  collectConfigFromForm();
  const g = state.config.genus;
  if (g >= 3 && state.config.chart_mode === 0) {
    state.config.chart_mode = 2;
    $("inpChartMode").value = 2;
  }
  state.config.uses_general_mode = g !== 2 || state.config.chart_mode !== 0 || state.config.svd_mode !== 0;
  if (state.config.uses_general_mode && state.config.pants.length !== 2 * g - 2) {
    generateAutoGraph();
    return;
  }
  renderFormFromConfig();
  refreshValidationAndModel();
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
  const pants = [];
  if (g === 2) {
    pants.push([1, 3, 2], [1, 2, 3]);
  } else {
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
  state.config.uses_general_mode = g !== 2 || state.config.chart_mode !== 0 || state.config.svd_mode !== 0;
  renderFormFromConfig();
  refreshValidationAndModel();
}

async function syncFormToRaw() {
  collectConfigFromForm();
  try {
    const res = await apiPost("/api/format-namelist", { config: state.config });
    $("rawNamelist").value = res.raw_text;
    state.validation = res.validation;
    if (res.surface_model) state.surfaceModel = res.surface_model;
    updateCliPreview(res.cli_preview);
    renderValidationBanner();
  } catch (err) {
    showToast(`Format error: ${err.message}`, "err");
  }
}

async function refreshValidationAndModel() {
  try {
    const res = await apiPost("/api/format-namelist", { config: state.config });
    state.validation = res.validation;
    if (res.surface_model) state.surfaceModel = res.surface_model;
    updateCliPreview(res.cli_preview);
    renderValidationBanner();
    renderSurfaceVisuals();
  } catch (err) {
    state.validation = { valid: false, errors: [err.message], warnings: [] };
    renderValidationBanner();
  }
}

function renderValidationBanner() {
  const b = $("validationBanner");
  const v = state.validation;
  if (!v.valid) {
    b.className = "validation-banner invalid";
    b.textContent = v.errors.join(" ");
  } else if (v.warnings?.length) {
    b.className = "validation-banner warn";
    b.textContent = `Valid · Note: ${v.warnings[0]}`;
  } else {
    b.className = "validation-banner valid";
    const g = state.config?.genus ?? 2;
    b.textContent = `Valid (g=${g}, ${2 * g - 2} pants, ${3 * g - 3} cuffs)`;
  }
}

/* ---------------- Surface Summary, Interactive Topology & Connected Domain ---------------- */

function renderSurfaceVisuals() {
  renderTopologySummary();
  drawTopologyGraph();
  drawDomain();
}

function renderTopologySummary() {
  const m = state.surfaceModel;
  if (!m) return;
  $("tmGenus").textContent = `g = ${m.genus}`;
  $("tmArea").textContent = `${m.area_pi}π`;
  $("tmEuler").textContent = `${m.euler_char}`;
  $("tmPantsCuffs").textContent = `${m.n_pants} / ${m.n_cuffs}`;
  const modeLabel = m.mode === "legacy" ? "Legacy" : (m.chart_mode === 2 ? "Opt B" : "Opt A");
  $("tmCharts").textContent = `${m.n_charts} (${modeLabel})`;
  $("tmLengths").textContent = `${m.min_cuff.toFixed(2)} – ${m.max_cuff.toFixed(2)}`;
  $("tmSpecial").textContent = `${m.n_self_loops} / ${m.n_bridges}`;
}

function setHoverHighlight(hl) {
  state.hoverHighlight = hl;

  // Highlight matching row in sidebar tables
  document.querySelectorAll("#cuffTable tr.highlighted, #pantsTable tr.highlighted").forEach((tr) => {
    tr.classList.remove("highlighted");
  });
  if (hl && hl.type === "cuff") {
    const tr = document.querySelector(`#cuffTable tr[data-cuff-row="${hl.id}"]`);
    if (tr) tr.classList.add("highlighted");
  } else if (hl && hl.type === "pants") {
    const tr = document.querySelector(`#pantsTable tr[data-pants-row="${hl.id}"]`);
    if (tr) tr.classList.add("highlighted");
  }

  // Update inspector subtitle
  const insp = $("topoInspector");
  const m = state.surfaceModel;
  if (!hl || !m) {
    insp.textContent = "Hover or drag pants nodes · click a cuff to focus";
  } else if (hl.type === "cuff") {
    const c = (m.cuffs || []).find((x) => x.id === hl.id);
    if (c) {
      const kind = c.is_paired_axis ? "Option B axis cuff" : (c.is_self_loop ? "Self-glued handle" : (c.is_bridge ? "Separating bridge" : "Glued seam cuff"));
      insp.textContent = `Cuff c${c.id}: ℓ = ${c.length.toFixed(4)}, τ = ${c.twist.toFixed(4)} · P${c.pants[0] + 1} ↔ P${c.pants[1] + 1} (${kind})`;
    }
  } else if (hl.type === "pants") {
    const col = m.pants_order?.[hl.id] || [];
    const ch = (m.charts || []).find((x) => x.pants_r === hl.id || x.pants_l === hl.id);
    const chTxt = ch ? `Chart C${ch.id} (${ch.is_paired ? "paired" : "single"})` : "";
    insp.textContent = `Pants P${hl.id + 1}: CCW cuffs (${col.map((x) => `c${x}`).join(" → ")}) · ${chTxt}`;
  }

  drawTopologyGraph();
  drawDomain();
}

function drawTopologyGraph() {
  if (!state.surfaceModel || !window.HyperTopology) return;
  window.HyperTopology.renderTopologySvg($("topologySvg"), state.surfaceModel, {
    layoutMode: $("topoLayoutSelect").value,
    showCharts: $("topoShowCharts").checked,
    showLabels: $("topoShowLabels").checked,
    highlightCuff: state.hoverHighlight?.type === "cuff" ? state.hoverHighlight.id : null,
    highlightPants: state.hoverHighlight?.type === "pants" ? state.hoverHighlight.id : null,
    onHover: (hl) => setHoverHighlight(hl),
    onSelectCuff: (cid) => {
      const inp = document.querySelector(`#cuffTable input[data-cuff-ell="${cid - 1}"]`);
      if (inp) {
        inp.focus();
        inp.select();
      }
    },
    onNodeMoved: () => drawTopologyGraph(),
  });
}

function drawDomain() {
  if (!window.HyperTopology) return;
  const proj = $("domainProjSelect").value;
  const m = state.surfaceModel;
  if (m) {
    $("domainMeta").textContent = `${m.n_pants} connected pants · ${m.n_charts} chart(s) · ${proj === "disk" ? "Poincaré Disk 𝔻" : "Upper Half-Plane ℍ"}`;
  }
  window.HyperTopology.drawConnectedDomain($("domainCanvas"), m, state.domainView, {
    proj,
    showLabels: $("domainShowLabels").checked,
    showTiling: $("domainTileToggle").checked,
    highlightCuff: state.hoverHighlight?.type === "cuff" ? state.hoverHighlight.id : null,
    highlightPants: state.hoverHighlight?.type === "pants" ? state.hoverHighlight.id : null,
  });
}

/* ---------------- Solver Execution with SSE Streaming ---------------- */

function closeEventSource() {
  if (state.eventSource) {
    state.eventSource.close();
    state.eventSource = null;
  }
}

async function startRun() {
  collectConfigFromForm();
  const useRaw = $("inpRunRaw").checked && $("sideTabRaw").classList.contains("active");

  const payload = {
    config: state.config,
    base_run_id: state.activeRunId,
    work_dir: state.activeWorkDir,
  };
  if (useRaw) {
    payload.raw_text = $("rawNamelist").value;
  }

  try {
    const res = await apiPost("/api/run", payload);
    closeEventSource();
    state.activeRunId = res.run_id;
    state.activeWorkDir = res.work_dir;
    state.consoleEvents = [];
    state.stderrCount = 0;
    updateCliPreview(res.cli_preview);
    updateAccordionSummaries();

    appendConsoleEvent({ stream: "meta", text: `$ ${res.cli_preview}` });
    appendConsoleEvent({ stream: "meta", text: `Workdir: ${res.work_dir}` });

    $("consoleMeta").textContent = `Running (${res.run_id}) · ${res.work_dir}`;
    $("btnRun").classList.add("hidden");
    $("btnCancel").classList.remove("hidden");
    $("runBadge").textContent = "running";
    $("runBadge").classList.remove("hidden");
    switchMainTab("console");

    connectRunStream(res.run_id);
  } catch (err) {
    showToast(`Cannot start solver: ${err.message}`, "err", 5500);
  }
}

function connectRunStream(runId) {
  closeEventSource();
  const es = new EventSource(`/api/run/${encodeURIComponent(runId)}/stream?since=0`);
  state.eventSource = es;

  es.addEventListener("log", (ev) => {
    try {
      const data = JSON.parse(ev.data);
      appendConsoleEvent(data);
    } catch {
      // ignore malformed chunk
    }
  });

  es.addEventListener("done", async (ev) => {
    closeEventSource();
    let info = { status: "completed", exit_code: 0, elapsed: 0, warnings: [] };
    try {
      info = JSON.parse(ev.data);
    } catch {
      // ignore
    }
    await handleRunFinished(runId, info);
  });

  es.onerror = () => {
    // Fallback check via snapshot if SSE drops unexpectedly
    closeEventSource();
    setTimeout(async () => {
      try {
        const snap = await apiGet(`/api/run/${encodeURIComponent(runId)}`);
        if (snap.status === "running" || snap.status === "starting") {
          connectRunStream(runId);
        } else {
          await handleRunFinished(runId, snap);
        }
      } catch (err) {
        $("btnRun").classList.remove("hidden");
        $("btnCancel").classList.add("hidden");
        $("runBadge").textContent = "disconnected";
        showToast(`Lost connection to solver stream: ${err.message}`, "err");
      }
    }, 600);
  };
}

async function handleRunFinished(runId, info) {
  $("btnRun").classList.remove("hidden");
  $("btnCancel").classList.add("hidden");
  $("runBadge").textContent = info.status;
  const elapsed = typeof info.elapsed === "number" ? `${info.elapsed.toFixed(2)}s` : "";
  $("consoleMeta").textContent = `Status: ${info.status} (exit ${info.exit_code}) · ${elapsed} · ${state.activeWorkDir || ""}`;
  appendConsoleEvent({ stream: "meta", text: `--- Process finished: status=${info.status}, exit_code=${info.exit_code}, elapsed=${elapsed} ---` });

  if (info.status === "completed") {
    try {
      const res = await apiGet(`/api/run/${encodeURIComponent(runId)}/results`);
      applyResults(res);
      showToast(`Solver completed in ${elapsed} (${res.eigenvalues.length} eigenvalues).`, "ok");
      if (res.eigenvalues.length > 0 || (res.sig?.rows?.length || 0) > 0) {
        switchMainTab("spectrum");
      }
    } catch (err) {
      showToast(`Failed to load results: ${err.message}`, "err");
    }
  } else if (info.status === "cancelled") {
    showToast("Solver cancelled.", "warn");
  } else {
    showToast(`Solver failed with exit code ${info.exit_code}. Check Run Console.`, "err", 6000);
  }
}

async function cancelRun() {
  if (!state.activeRunId) return;
  try {
    await apiPost(`/api/run/${encodeURIComponent(state.activeRunId)}/cancel`, {});
    showToast("Cancellation requested...", "warn");
  } catch (err) {
    showToast(`Cancel error: ${err.message}`, "err");
  }
}

function appendConsoleEvent(evt) {
  state.consoleEvents.push(evt);
  if (evt.stream === "stderr" && evt.text.trim()) {
    state.stderrCount++;
  }
  updateStderrBadge();

  if (state.consoleFilter === "stderr" && evt.stream !== "stderr") return;
  const logEl = $("consoleLog");
  const div = document.createElement("div");
  div.className = `log-line ${evt.stream || "stdout"}`;
  div.textContent = evt.text;
  logEl.appendChild(div);
  logEl.scrollTop = logEl.scrollHeight;
}

function setConsoleFilter(mode) {
  state.consoleFilter = mode;
  $("btnFilterAll").classList.toggle("active", mode === "all");
  $("btnFilterStderr").classList.toggle("active", mode === "stderr");
  renderConsoleLog();
}

function updateStderrBadge() {
  const b = $("stderrCountBadge");
  b.textContent = state.stderrCount;
  b.classList.toggle("hidden", state.stderrCount === 0);
}

function renderConsoleLog() {
  const logEl = $("consoleLog");
  logEl.innerHTML = "";
  const frag = document.createDocumentFragment();
  for (const evt of state.consoleEvents) {
    if (state.consoleFilter === "stderr" && evt.stream !== "stderr") continue;
    const div = document.createElement("div");
    div.className = `log-line ${evt.stream || "stdout"}`;
    div.textContent = evt.text;
    frag.appendChild(div);
  }
  logEl.appendChild(frag);
  logEl.scrollTop = logEl.scrollHeight;
  updateStderrBadge();
}

function applyResults(res) {
  state.results = res;
  state.sigWindow.lmin = null;
  state.sigWindow.lmax = null;
  syncSigRangeInputs();
  if (res.work_dir) state.activeWorkDir = res.work_dir;
  if (res.surface_model) state.surfaceModel = res.surface_model;
  updateAccordionSummaries();
  renderSurfaceVisuals();
  renderEigenvalueTable();
  drawSigPlot();
  renderPsiFileList();
  renderSolverWarnings(res.warnings || []);

  const badge = $("eigCountBadge");
  const cnt = (res.eigenvalues || []).length;
  badge.textContent = cnt;
  badge.classList.toggle("hidden", cnt === 0);
}

function renderSolverWarnings(warnings) {
  const el = $("solverWarningsBanner");
  if (!warnings || warnings.length === 0) {
    el.classList.add("hidden");
    el.textContent = "";
    return;
  }
  el.classList.remove("hidden");
  el.innerHTML = `<strong>Solver warnings (${warnings.length}):</strong> ` +
    warnings.slice(0, 4).map((w) => `<span>${escapeHtml(w)}</span>`).join(" · ") +
    (warnings.length > 4 ? ` (+${warnings.length - 4} more in Run Console)` : "");
}

function escapeHtml(s) {
  return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
}

/* ---------------- Runs & Directory Browser Modal ---------------- */

async function openLoadDirModal() {
  $("loadDirModal").classList.remove("hidden");
  $("loadDirInput").value = state.activeWorkDir || state.browsePath || "";
  try {
    const res = await apiGet("/api/runs");
    const list = $("recentRunsList");
    list.innerHTML = "";
    if (!res.runs || res.runs.length === 0) {
      list.innerHTML = '<div class="empty-cell">No saved runs in .gui_runs/ yet.</div>';
      return;
    }
    res.runs.forEach((r) => {
      const item = document.createElement("div");
      item.className = "run-item";
      const dt = r.mtime ? new Date(r.mtime * 1000).toLocaleString() : "";
      item.innerHTML = `
        <div>
          <div class="run-item-title">${escapeHtml(r.run_id)}</div>
          <div class="run-item-sub">${escapeHtml(r.work_dir)}</div>
        </div>
        <div style="text-align:right">
          <div class="status-pill ${r.status === "completed" || r.status === "saved" ? "ok" : ""}">${escapeHtml(r.status)}</div>
          <div class="run-item-sub">${dt}</div>
        </div>
      `;
      item.addEventListener("click", () => loadDirectory(r.work_dir));
      list.appendChild(item);
    });
  } catch (err) {
    showToast(`Could not load recent runs: ${err.message}`, "err");
  }
}

async function browseDirectories(dirPath) {
  try {
    const res = await apiGet(`/api/browse-dirs?path=${encodeURIComponent(dirPath || "")}`);
    state.browsePath = res.current;
    $("loadDirInput").value = res.current;
    $("btnBrowseUp").dataset.parent = res.parent || "";
    $("btnBrowseUp").disabled = !res.parent;

    const list = $("browseDirList");
    list.innerHTML = "";
    if (res.subdirs.length === 0) {
      list.innerHTML = '<div class="empty-cell">No subdirectories here. Click "Load Selected Path" to load this folder.</div>';
      return;
    }
    res.subdirs.forEach((d) => {
      const item = document.createElement("div");
      item.className = "run-item";
      item.innerHTML = `
        <div class="run-item-title">📁 ${escapeHtml(d.name)}</div>
        <div>${d.has_outputs ? '<span class="status-pill ok">has outputs</span>' : ""}</div>
      `;
      item.addEventListener("click", () => browseDirectories(d.path));
      item.addEventListener("dblclick", () => loadDirectory(d.path));
      list.appendChild(item);
    });
  } catch (err) {
    showToast(`Browse error: ${err.message}`, "err");
  }
}

async function loadDirectory(dir) {
  try {
    const res = await apiPost("/api/load-directory", { dir });
    $("loadDirModal").classList.add("hidden");
    state.activeWorkDir = res.work_dir;
    if (res.config) {
      state.config = res.config;
      state.validation = res.validation || { valid: true, errors: [], warnings: [] };
      $("rawNamelist").value = res.raw_text || "";
      updateCliPreview(res.cli_preview);
      renderFormFromConfig();
    }
    applyResults(res);
    showToast(`Loaded directory ${dir}`, "ok");
    switchMainTab("spectrum");
  } catch (err) {
    showToast(`Error loading directory: ${err.message}`, "err", 5000);
  }
}

/* ---------------- Eigenvalue Table & Sigma Plot ---------------- */

function renderEigenvalueTable() {
  const rows = state.results.eigenvalues || [];
  const tbody = $("eigTable").querySelector("tbody");
  tbody.innerHTML = "";

  $("eigWorkDirLabel").textContent = state.results.work_dir || "No run loaded";
  $("statCount").textContent = rows.length;
  const totalMult = rows.reduce((acc, r) => acc + (r.mult ?? 1), 0);
  $("statMult").textContent = rows.length ? totalMult : 0;

  if (state.results.weyl_check) {
    const m = state.results.weyl_check.match(/~?\s*([0-9.]+)\s*modes/i);
    $("statWeyl").textContent = m ? m[1] : state.results.weyl_check.replace("Weyl check:", "").trim();
  } else {
    const g = state.config?.genus ?? 2;
    const l0 = state.config?.lam0 ?? 0;
    const l1 = state.config?.lam1 ?? 20;
    $("statWeyl").textContent = ((g - 1) * Math.max(0, l1 - l0)).toFixed(1);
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
  if (!rows.length) {
    showToast("No eigenvalues to export.", "warn");
    return;
  }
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

const SIG_PAD = { l: 54, r: 18, t: 20, b: 34 };

function getSigFullRange() {
  const rows = state.results.sig?.rows || [];
  if (!rows.length) return null;
  let lmin = rows[0].lambda, lmax = rows[0].lambda;
  for (let i = 1; i < rows.length; i++) {
    const l = rows[i].lambda;
    if (l < lmin) lmin = l;
    if (l > lmax) lmax = l;
  }
  return { lmin, lmax };
}

function getSigActiveRange() {
  const full = getSigFullRange();
  if (!full) return null;
  const lo = state.sigWindow.lmin != null ? Math.max(full.lmin, state.sigWindow.lmin) : full.lmin;
  const hi = state.sigWindow.lmax != null ? Math.min(full.lmax, state.sigWindow.lmax) : full.lmax;
  if (!(hi > lo)) return full;
  return { lmin: lo, lmax: hi, full };
}

function syncSigRangeInputs() {
  const range = getSigActiveRange();
  const inMin = $("sigLamMin");
  const inMax = $("sigLamMax");
  if (!inMin || !inMax) return;
  if (!range) {
    inMin.value = "";
    inMax.value = "";
    return;
  }
  const span = range.lmax - range.lmin;
  const dec = span < 0.05 ? 4 : (span < 0.5 ? 3 : (span < 5 ? 2 : 1));
  inMin.value = Number(range.lmin.toFixed(dec));
  inMax.value = Number(range.lmax.toFixed(dec));
}

function setSigWindow(lo, hi) {
  const full = getSigFullRange();
  if (!full) return;
  const clampedLo = Math.max(full.lmin, Math.min(lo, hi));
  const clampedHi = Math.min(full.lmax, Math.max(lo, hi));
  if (clampedHi - clampedLo <= 1e-9) return;
  if (clampedLo <= full.lmin + 1e-9 && clampedHi >= full.lmax - 1e-9) {
    state.sigWindow.lmin = null;
    state.sigWindow.lmax = null;
  } else {
    state.sigWindow.lmin = clampedLo;
    state.sigWindow.lmax = clampedHi;
  }
  syncSigRangeInputs();
  drawSigPlot();
}

function resetSigWindow() {
  state.sigWindow.lmin = null;
  state.sigWindow.lmax = null;
  syncSigRangeInputs();
  drawSigPlot();
}

function applySigInputs() {
  const full = getSigFullRange();
  if (!full) return;
  const lo = parseFloatOrNull($("sigLamMin").value);
  const hi = parseFloatOrNull($("sigLamMax").value);
  if (lo === null && hi === null) {
    resetSigWindow();
    return;
  }
  const effLo = lo !== null ? lo : full.lmin;
  const effHi = hi !== null ? hi : full.lmax;
  if (!(effHi > effLo)) {
    showToast("λ max must be greater than λ min.", "warn");
    syncSigRangeInputs();
    return;
  }
  setSigWindow(effLo, effHi);
}

function setupSigCanvasInteractions() {
  const canvas = $("sigCanvas");
  const sw = state.sigWindow;

  const clientXToLambda = (clientX) => {
    const range = getSigActiveRange();
    if (!range) return null;
    const rect = canvas.getBoundingClientRect();
    const pw = Math.max(1, rect.width - SIG_PAD.l - SIG_PAD.r);
    const mx = Math.max(SIG_PAD.l, Math.min(rect.width - SIG_PAD.r, clientX - rect.left));
    return range.lmin + ((mx - SIG_PAD.l) / pw) * (range.lmax - range.lmin);
  };

  canvas.addEventListener("mousedown", (e) => {
    if (e.button !== 0 || !getSigActiveRange()) return;
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    if (mx < SIG_PAD.l || mx > rect.width - SIG_PAD.r) return;
    sw.dragging = true;
    sw.dragStartX = mx;
    sw.dragCurX = mx;
  });

  window.addEventListener("mousemove", (e) => {
    if (!sw.dragging) return;
    const rect = canvas.getBoundingClientRect();
    sw.dragCurX = Math.max(SIG_PAD.l, Math.min(rect.width - SIG_PAD.r, e.clientX - rect.left));
    const l1 = clientXToLambda(rect.left + sw.dragStartX);
    const l2 = clientXToLambda(rect.left + sw.dragCurX);
    if (l1 != null && l2 != null) {
      $("sigHoverInfo").textContent = `Zoom window: λ ∈ [${Math.min(l1, l2).toFixed(4)}, ${Math.max(l1, l2).toFixed(4)}]`;
    }
    drawSigPlot();
  });

  window.addEventListener("mouseup", (e) => {
    if (!sw.dragging) return;
    sw.dragging = false;
    const rect = canvas.getBoundingClientRect();
    const dx = Math.abs(sw.dragCurX - sw.dragStartX);
    if (dx >= 6) {
      const l1 = clientXToLambda(rect.left + sw.dragStartX);
      const l2 = clientXToLambda(rect.left + sw.dragCurX);
      if (l1 != null && l2 != null && Math.abs(l2 - l1) > 1e-7) {
        setSigWindow(l1, l2);
        return;
      }
    } else if (e.target === canvas) {
      // Short click copies nearest dip λ to Eigenfunction Plotter
      const best = getSigNearest(e);
      if (best) {
        $("psiLambdaInput").value = best.lambda.toFixed(8);
        showToast(`Copied λ = ${best.lambda.toFixed(6)} to Eigenfunction Plotter.`, "ok");
      }
    }
    drawSigPlot();
  });

  canvas.addEventListener("mousemove", (e) => {
    if (sw.dragging) return;
    onSigHover(e);
  });

  canvas.addEventListener("mouseleave", () => {
    if (sw.hoverLam !== null) {
      sw.hoverLam = null;
      sw.hoverSig = null;
      drawSigPlot();
    }
  });

  canvas.addEventListener("dblclick", () => {
    resetSigWindow();
  });

  canvas.addEventListener("wheel", (e) => {
    const range = getSigActiveRange();
    if (!range) return;
    e.preventDefault();
    const center = clientXToLambda(e.clientX);
    if (center == null) return;
    const factor = e.deltaY < 0 ? 0.78 : 1 / 0.78;
    const newLo = center - (center - range.lmin) * factor;
    const newHi = center + (range.lmax - center) * factor;
    setSigWindow(newLo, newHi);
  }, { passive: false });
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

  const range = getSigActiveRange();
  const lmin = range.lmin, lmax = range.lmax;
  const pad = SIG_PAD;
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;

  // Include 1 neighbor outside each edge so curve connects smoothly to plot borders
  let firstIdx = 0;
  while (firstIdx < rows.length - 1 && rows[firstIdx + 1].lambda < lmin) firstIdx++;
  let lastIdx = rows.length - 1;
  while (lastIdx > firstIdx && rows[lastIdx - 1].lambda > lmax) lastIdx--;
  const visibleRows = rows.slice(firstIdx, lastIdx + 1);

  const logs = visibleRows.map((r) => Math.log10(Math.max(1e-16, r.sigmas[0] || 1e-16)));
  const ymin = Math.floor(Math.min(...logs, -4));
  const ymax = Math.ceil(Math.max(...logs, 0));

  const xPx = (l) => pad.l + ((l - lmin) / (lmax - lmin || 1)) * pw;
  const yPx = (lg) => pad.t + ((ymax - lg) / (ymax - ymin || 1)) * ph;

  // Horizontal log grid
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.fillStyle = "#94a3b8";
  ctx.font = "10.5px monospace";
  ctx.textAlign = "right";
  const yStep = (ymax - ymin) > 10 ? 2 : 1;
  for (let y = ymin; y <= ymax; y += yStep) {
    const py = yPx(y);
    ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(w - pad.r, py); ctx.stroke();
    ctx.fillText(`1e${y}`, pad.l - 6, py + 3);
  }

  // Clipped plot region
  ctx.save();
  ctx.beginPath();
  ctx.rect(pad.l, pad.t, pw, ph);
  ctx.clip();

  // Eigenvalue vertical markers inside active window
  ctx.strokeStyle = "rgba(34, 197, 94, 0.38)";
  (state.results.eigenvalues || []).forEach((ev) => {
    if (ev.lambda < lmin || ev.lambda > lmax) return;
    const px = xPx(ev.lambda);
    ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, h - pad.b); ctx.stroke();
  });

  // sig0 threshold line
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
  visibleRows.forEach((r, i) => {
    const px = xPx(r.lambda);
    const py = yPx(logs[i]);
    if (i === 0) ctx.moveTo(px, py);
    else ctx.lineTo(px, py);
  });
  ctx.strokeStyle = "#3b82f6";
  ctx.lineWidth = 1.75;
  ctx.stroke();

  // Hover crosshair dot
  const sw = state.sigWindow;
  if (!sw.dragging && sw.hoverLam != null && sw.hoverLam >= lmin && sw.hoverLam <= lmax && sw.hoverSig != null) {
    const hx = xPx(sw.hoverLam);
    const hy = yPx(Math.log10(Math.max(1e-16, sw.hoverSig)));
    ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(hx, pad.t); ctx.lineTo(hx, h - pad.b); ctx.stroke();
    ctx.beginPath(); ctx.arc(hx, hy, 3.8, 0, Math.PI * 2);
    ctx.fillStyle = "#60a5fa";
    ctx.fill();
    ctx.strokeStyle = "#080c12";
    ctx.lineWidth = 1.3;
    ctx.stroke();
  }

  // Active drag-zoom brush overlay
  if (sw.dragging) {
    const x1 = Math.min(sw.dragStartX, sw.dragCurX);
    const x2 = Math.max(sw.dragStartX, sw.dragCurX);
    ctx.fillStyle = "rgba(59, 130, 246, 0.18)";
    ctx.fillRect(x1, pad.t, x2 - x1, ph);
    ctx.strokeStyle = "rgba(96, 165, 250, 0.85)";
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.moveTo(x1, pad.t); ctx.lineTo(x1, h - pad.b);
    ctx.moveTo(x2, pad.t); ctx.lineTo(x2, h - pad.b);
    ctx.stroke();
  }

  ctx.restore();

  // X axis labels with adaptive decimal precision
  const span = lmax - lmin;
  const xDec = span < 0.05 ? 4 : (span < 0.5 ? 3 : (span < 5 ? 2 : 1));
  ctx.fillStyle = "#94a3b8";
  ctx.textAlign = "center";
  for (let k = 0; k <= 5; k++) {
    const lv = lmin + (k / 5) * span;
    ctx.fillText(lv.toFixed(xDec), xPx(lv), h - 10);
  }
}

function getSigNearest(e) {
  const rows = state.results.sig?.rows || [];
  const range = getSigActiveRange();
  if (!rows.length || !range) return null;
  const rect = $("sigCanvas").getBoundingClientRect();
  const mx = e.clientX - rect.left;
  const pw = Math.max(1, rect.width - SIG_PAD.l - SIG_PAD.r);
  const targetL = range.lmin + ((mx - SIG_PAD.l) / pw) * (range.lmax - range.lmin);
  return rows.reduce((a, b) => (Math.abs(b.lambda - targetL) < Math.abs(a.lambda - targetL) ? b : a));
}

function onSigHover(e) {
  const best = getSigNearest(e);
  if (!best) return;
  state.sigWindow.hoverLam = best.lambda;
  state.sigWindow.hoverSig = best.sigmas[0] ?? 0;
  $("sigHoverInfo").textContent = `λ = ${best.lambda.toFixed(6)} · σ₁ = ${(best.sigmas[0] ?? 0).toExponential(4)}`;
  drawSigPlot();
}

/* ---------------- Eigenfunction Plotter (Full Poincare Disk Tiling + UHP) ---------------- */

async function computeAndPlotEigenfunction(lam) {
  collectConfigFromForm();
  const preset = $("psiDlPreset").value;
  const dl = preset === "custom" ? (parseFloatOrNull($("inpDl").value) ?? 0.08) : parseFloat(preset);

  $("psiBusyOverlay").classList.remove("hidden");
  $("psiBusyText").textContent = `Evaluating task=5 at λ = ${lam.toFixed(8)} (dl = ${dl})...`;
  $("psiStatus").textContent = `Computing λ = ${lam.toFixed(8)}...`;

  try {
    const res = await apiPost("/api/plot-eigenfunction", {
      config: state.config,
      lambda: lam,
      dl,
      run_id: state.activeRunId,
    });
    loadPsiData(res, lam);
  } catch (err) {
    $("psiStatus").textContent = `Error: ${err.message}`;
    showToast(`Eigenfunction plot failed: ${err.message}`, "err", 5500);
  } finally {
    $("psiBusyOverlay").classList.add("hidden");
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
      try {
        const q = state.activeRunId
          ? `run_id=${encodeURIComponent(state.activeRunId)}&file=${encodeURIComponent(item.file)}`
          : `dir=${encodeURIComponent(state.results.work_dir)}&file=${encodeURIComponent(item.file)}`;
        const psi = await apiGet(`/api/psi?${q}`);
        loadPsiData(psi, item.lambda);
      } catch (err) {
        showToast(`Failed to load ${item.file}: ${err.message}`, "err");
      }
    });
    container.appendChild(btn);
  });
}

function loadPsiData(psi, lam) {
  state.psi = psi;
  state.psiMode = 0;
  state.psiRecenter = { u: 0, v: 0 };
  const sel = $("psiModeSelect");
  sel.innerHTML = "";
  for (let m = 0; m < (psi.n_modes || 1); m++) {
    const opt = document.createElement("option");
    opt.value = m;
    opt.textContent = `Mode ${m + 1}`;
    sel.appendChild(opt);
  }
  const nIn = psi.n_inside ?? psi.n_points;
  $("psiStatus").textContent = `λ = ${Number(lam).toFixed(8)} · ${nIn.toLocaleString()} domain samples · ${psi.n_modes} mode(s)`;
  resetView(state.psiView);
  drawPsi(false);
}

function drawPsi(interactive = false) {
  const canvas = $("psiCanvas");
  const psi = state.psi;
  if (!psi || !psi.n_modes) {
    const { ctx, w, h } = fitCanvas(canvas);
    ctx.clearRect(0, 0, w, h);
    ctx.fillStyle = "#64748b";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText('Select an eigenvalue in "Eigenvalues & Spectrum" ("Plot ψ") or enter λ above.', w / 2, h / 2);
    return;
  }

  const cmap = $("psiCmapSelect").value;
  const proj = $("psiProjSelect").value;
  const showNodal = $("psiNodalToggle").checked;
  const showDomain = $("psiDomainToggle").checked;
  const showTilingGrid = $("psiTilingToggle").checked;
  const maxAbs = psi.mode_stats?.[state.psiMode]?.max_abs || 1.0;

  if ((proj === "disk_full" || proj === "disk_domain") && psi.tiler && psi.pants_grids && window.HyperDiskTiler) {
    const info = window.HyperDiskTiler.renderPsiDisk(canvas, psi, state.psiMode, state.psiView, {
      fullTiling: proj === "disk_full",
      cmap,
      showNodal,
      showDomain,
      showTilingGrid,
      recenter: state.psiRecenter,
      interactive,
    });
    $("psiRenderMeta").textContent = `${proj === "disk_full" ? "Tiled 𝔻" : "Domain 𝔻"} · ${info.elapsedMs.toFixed(0)} ms`;
  } else {
    drawPsiUhp(canvas, psi, state.psiMode, cmap, showNodal, showDomain);
    $("psiRenderMeta").textContent = "Upper Half-Plane ℍ";
  }

  drawColorbar(cmap, maxAbs);
}

function drawPsiUhp(canvas, psi, modeIdx, cmap, showNodal, showDomain) {
  const { ctx, w, h } = fitCanvas(canvas);
  ctx.clearRect(0, 0, w, h);

  const grids = window.HyperDiskTiler.decodePsiGrids(psi);
  const maxAbs = psi.mode_stats?.[modeIdx]?.max_abs || 1.0;
  if (!grids.length) return;

  // Compute global UHP bounds using each grid's x_offset so multi-chart panels display side-by-side cleanly
  let xmin = Infinity, xmax = -Infinity, ymax = 0;
  grids.forEach((g) => {
    if (!g.nx || !g.ny) return;
    const x0 = g.x0 + g.x_offset;
    const x1 = x0 + (g.nx - 1) * g.dx;
    const y1 = g.y0 + (g.ny - 1) * g.dy;
    xmin = Math.min(xmin, x0);
    xmax = Math.max(xmax, x1);
    ymax = Math.max(ymax, y1);
  });
  if (!Number.isFinite(xmin)) return;

  const spanX = (xmax - xmin) + (psi.dx || 0.1);
  const spanY = ymax + (psi.dy || 0.1);
  const scale = Math.min((w - 50) / spanX, (h - 50) / spanY);
  const ox = (w - spanX * scale) / 2 - xmin * scale;
  const oy = h - 25;
  const toPx = (x, y) => [ox + x * scale, oy - y * scale];

  ctx.save();
  ctx.translate(state.psiView.ox, state.psiView.oy);
  ctx.scale(state.psiView.scale, state.psiView.scale);

  grids.forEach((g) => {
    const arr = g.modes[modeIdx];
    if (!arr || !g.nx || !g.ny) return;
    const cellW = g.dx * scale + 0.7;
    const cellH = g.dy * scale + 0.7;

    for (let iy = 0; iy < g.ny; iy++) {
      const y = g.y0 + iy * g.dy;
      const rowOff = iy * g.nx;
      for (let ix = 0; ix < g.nx; ix++) {
        const val = arr[rowOff + ix];
        if (Number.isNaN(val)) continue;
        const x = g.x0 + g.x_offset + ix * g.dx;
        const t = cmap === "rdbu" || cmap === "twilight"
          ? 0.5 + 0.5 * (val / maxAbs)
          : Math.abs(val) / maxAbs;
        const [r, gg, b] = window.HyperDiskTiler.colormapRgb(t, cmap);
        const [px, py] = toPx(x - g.dx / 2, y + g.dy / 2);
        ctx.fillStyle = `rgb(${r},${gg},${b})`;
        ctx.fillRect(px, py, cellW, cellH);

        if (showNodal) {
          const vr = ix + 1 < g.nx ? arr[rowOff + ix + 1] : NaN;
          const vu = iy + 1 < g.ny ? arr[rowOff + g.nx + ix] : NaN;
          if ((!Number.isNaN(vr) && val * vr < 0) || (!Number.isNaN(vu) && val * vu < 0)) {
            const [nx, ny] = toPx(x, y);
            ctx.fillStyle = "rgba(10,14,22,0.9)";
            ctx.fillRect(nx - 1, ny - 1, 2.2, 2.2);
          }
        }
      }
    }
  });

  if (showDomain && psi.domain?.polygons) {
    psi.domain.polygons.forEach((poly) => {
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < poly.length; i++) {
        const [x1, y1] = poly[i];
        const [x2, y2] = poly[(i + 1) % poly.length];
        for (const [gx, gy] of window.HyperTopology.uhpGeodesicPoints(x1, y1, x2, y2, 18)) {
          const [px, py] = toPx(gx, gy);
          if (!started) { ctx.moveTo(px, py); started = true; }
          else ctx.lineTo(px, py);
        }
      }
      ctx.closePath();
      ctx.strokeStyle = "rgba(255,255,255,0.65)";
      ctx.lineWidth = 1.4 / state.psiView.scale;
      ctx.stroke();
    });
  }

  ctx.restore();
}

function drawColorbar(cmap, maxAbs) {
  const cb = $("psiColorbar");
  const ctx = cb.getContext("2d");
  const w = cb.width, h = cb.height;
  ctx.clearRect(0, 0, w, h);

  const barX = 6, barW = 16, barY = 14, barH = h - 28;
  for (let y = 0; y < barH; y++) {
    const t = 1 - y / barH;
    const [r, g, b] = window.HyperDiskTiler.colormapRgb(t, cmap);
    ctx.fillStyle = `rgb(${r},${g},${b})`;
    ctx.fillRect(barX, barY + y, barW, 1);
  }
  ctx.strokeStyle = "#475569";
  ctx.strokeRect(barX, barY, barW, barH);

  ctx.fillStyle = "#cbd5e1";
  ctx.font = "10px monospace";
  ctx.textAlign = "left";
  const div = cmap === "rdbu" || cmap === "twilight";
  ctx.fillText(`+${maxAbs.toFixed(2)}`, 26, barY + 6);
  ctx.fillText(div ? "0.00" : `${(maxAbs / 2).toFixed(2)}`, 26, barY + barH / 2 + 3);
  ctx.fillText(div ? `-${maxAbs.toFixed(2)}` : "0.00", 26, barY + barH);
}

function onPsiHover(e) {
  const psi = state.psi;
  if (!psi || !psi.n_modes) return;
  const proj = $("psiProjSelect").value;
  if ((proj === "disk_full" || proj === "disk_domain") && psi.tiler && window.HyperDiskTiler) {
    const rect = $("psiCanvas").getBoundingClientRect();
    const res = window.HyperDiskTiler.queryPsiDisk(
      $("psiCanvas"), psi, state.psiMode, state.psiView,
      { recenter: state.psiRecenter },
      e.clientX - rect.left, e.clientY - rect.top
    );
    if (res && !Number.isNaN(res.val)) {
      $("psiHoverReadout").innerHTML =
        `<div>w: (${res.u.toFixed(2)}, ${res.v.toFixed(2)})</div>` +
        `<div>P${res.pants_id + 1} (d=${res.steps})</div>` +
        `<div>ψ: ${res.val.toExponential(3)}</div>`;
    }
  }
}

function onPsiDoubleClick(e) {
  const proj = $("psiProjSelect").value;
  if (proj !== "disk_full" && proj !== "disk_domain") return;
  const canvas = $("psiCanvas");
  const rect = canvas.getBoundingClientRect();
  const w = rect.width, h = rect.height;
  const rad = Math.min(w, h) * 0.455;
  const cx = w / 2, cy = h / 2;
  const invScale = 1.0 / (state.psiView.scale * rad);
  const u0 = (e.clientX - rect.left - (state.psiView.ox + cx * state.psiView.scale)) * invScale;
  const v0 = ((state.psiView.oy + cy * state.psiView.scale) - (e.clientY - rect.top)) * invScale;
  if (u0 * u0 + v0 * v0 >= 0.96 * 0.96) return;

  // Compose Mobius recenter so clicked point moves smoothly to the center of D
  const [nu, nv] = window.HyperDiskTiler.diskRecenter(u0, v0, state.psiRecenter.u, state.psiRecenter.v);
  state.psiRecenter = { u: nu, v: nv };
  resetView(state.psiView);
  drawPsi(false);
}

/* ---------------- Canvas Pan/Zoom Helpers ---------------- */

function resetView(view) {
  view.scale = 1;
  view.ox = 0;
  view.oy = 0;
}

function setupCanvasInteractions(canvasId, view, redraw) {
  const canvas = $(canvasId);
  let wheelTimer = null;

  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 1.14 : 1 / 1.14;
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;
    view.ox = mx - (mx - view.ox) * factor;
    view.oy = my - (my - view.oy) * factor;
    view.scale = Math.max(0.4, Math.min(25, view.scale * factor));
    redraw(true);
    clearTimeout(wheelTimer);
    wheelTimer = setTimeout(() => redraw(false), 120);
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
    redraw(true);
  });
  window.addEventListener("mouseup", () => {
    if (!view.dragging) return;
    view.dragging = false;
    redraw(false);
  });
}

function exportCanvasPng(canvasId, filename) {
  const canvas = $(canvasId);
  const a = document.createElement("a");
  a.href = canvas.toDataURL("image/png");
  a.download = filename;
  a.click();
}

/* ---------------- Spectral Determinant (scripts/spectral_determinant.py) ---------------- */

function populateReferenceSpectraSelect() {
  const sel = $("detSourceSelect");
  if (!sel) return;
  // Remove previously appended reference options
  Array.from(sel.querySelectorAll("option[data-ref]")).forEach((o) => o.remove());
  for (const ref of state.referenceSpectra || []) {
    const opt = document.createElement("option");
    opt.value = `reference:${ref.name}`;
    opt.dataset.ref = "1";
    opt.textContent = `Reference: ${ref.name} (g=${ref.genus}, pairs)`;
    sel.appendChild(opt);
  }
  updateDetCliPreview();
}

function syncDetDefaultsFromSurface() {
  const src = $("detSourceSelect").value;
  if (!src.startsWith("reference:") && state.config?.genus) {
    $("detGenus").value = state.config.genus;
    if (!$("detSystole").value.trim() && state.surfaceModel?.min_cuff) {
      $("detSystole").value = state.surfaceModel.min_cuff.toFixed(6);
    }
  }
  updateDetCliPreview();
}

function onDetSourceChange() {
  const src = $("detSourceSelect").value;
  if (src.startsWith("reference:")) {
    const name = src.slice("reference:".length);
    const ref = (state.referenceSpectra || []).find((r) => r.name === name);
    if (ref) {
      $("detGenus").value = ref.genus;
      $("detSystole").value = ref.systole != null ? ref.systole.toFixed(6) : "";
    }
  } else {
    syncDetDefaultsFromSurface();
  }
  updateDetCliPreview();
}

function updateDetCliPreview() {
  const src = $("detSourceSelect").value;
  const g = parseIntOrNull($("detGenus").value) ?? 2;
  const t0Min = parseFloatOrNull($("detT0Min").value) ?? 0.05;
  const t0Max = parseFloatOrNull($("detT0Max").value) ?? 0.45;
  const t0 = parseFloatOrNull($("detT0").value);
  const sigTol = parseFloatOrNull($("detSigTol").value) ?? 1e-3;
  const gapMin = parseFloatOrNull($("detGapMin").value) ?? 20;
  const systole = parseFloatOrNull($("detSystole").value);
  const tailCorrect = $("detTailCorrect").checked;

  let fileArg = "eig.000";
  let fmt = "eig";
  if (src.startsWith("reference:")) {
    fileArg = `examples/${src.slice("reference:".length)}`;
    fmt = "pairs";
  } else if (src === "table") {
    fileArg = "eigenvalues_pairs.dat";
    fmt = "pairs";
  }

  const parts = [
    "python3", "scripts/spectral_determinant.py", fileArg,
    "--genus", String(g),
    "--format", fmt,
    "--sig-tol", String(sigTol),
    "--gap-min", String(gapMin),
    "--t0-min", String(t0Min),
    "--t0-max", String(t0Max),
  ];
  if (t0 !== null) parts.push("--t0", String(t0));
  parts.push("--sweep");
  if (tailCorrect) parts.push("--tail-correct");
  if (systole !== null) parts.push("--systole", String(systole));
  $("detCliPreview").textContent = parts.join(" ");
}

async function calculateSpectralDeterminant() {
  const src = $("detSourceSelect").value;
  const payload = {
    source: src,
    genus: parseIntOrNull($("detGenus").value) ?? (state.config?.genus ?? 2),
    t0_min: parseFloatOrNull($("detT0Min").value) ?? 0.05,
    t0_max: parseFloatOrNull($("detT0Max").value) ?? 0.45,
    t0: parseFloatOrNull($("detT0").value),
    sig_tol: parseFloatOrNull($("detSigTol").value) ?? 1e-3,
    gap_min: parseFloatOrNull($("detGapMin").value) ?? 20,
    systole: parseFloatOrNull($("detSystole").value),
    tail_correct: $("detTailCorrect").checked,
    run_id: state.activeRunId,
    work_dir: state.activeWorkDir,
    eigenvalues: state.results.eigenvalues || [],
  };

  $("btnCalcDet").disabled = true;
  $("detOutputMeta").textContent = "Running scripts/spectral_determinant.py...";

  try {
    const res = await apiPost("/api/spectral-determinant", payload);
    state.detResult = res;
    $("detCliPreview").textContent = res.cli_preview;
    $("detOutputLog").textContent = (res.stdout || "") + (res.stderr ? `\n--- stderr ---\n${res.stderr}` : "");
    const s = res.summary || {};
    $("detOutputMeta").textContent = `${res.source} · ${s.n_distinct ?? "?"} eigenvalues (${s.n_total ?? "?"} modes) · λ ∈ [${s.lam_min != null ? s.lam_min.toFixed(3) : "?"}, ${s.lam_max != null ? s.lam_max.toFixed(3) : "?"}]`;

    $("detStatVal").textContent = s.det != null ? s.det.toFixed(10) : "—";
    $("detStatLog").textContent = s.log_det != null ? s.log_det.toFixed(10) : "—";
    $("detStatT0").textContent = s.t0 != null
      ? (s.slope != null ? `${s.t0.toFixed(5)} (${s.slope.toExponential(1)})` : `${s.t0.toFixed(5)} (fixed)`)
      : "—";
    const tailStr = s.weyl_tail != null ? s.weyl_tail.toExponential(2) : "—";
    const sysStr = s.systole_scale != null ? ` / ${s.systole_scale.toExponential(2)}` : "";
    $("detStatTail").textContent = `${tailStr}${sysStr}`;

    const warnEl = $("detWarningsBanner");
    if (res.warnings && res.warnings.length > 0) {
      warnEl.classList.remove("hidden");
      warnEl.innerHTML = `<strong>Warnings (${res.warnings.length}):</strong> ` +
        res.warnings.slice(0, 3).map(escapeHtml).join(" · ");
    } else {
      warnEl.classList.add("hidden");
      warnEl.textContent = "";
    }

    drawDetPlot();
    showToast(`det'(Δ) ≈ ${s.det != null ? s.det.toFixed(6) : "computed"}`, "ok");
  } catch (err) {
    $("detOutputMeta").textContent = `Error: ${err.message}`;
    showToast(`Spectral determinant failed: ${err.message}`, "err", 5500);
  } finally {
    $("btnCalcDet").disabled = false;
  }
}

function drawDetPlot() {
  const canvas = $("detCanvas");
  if (!canvas) return;
  const { ctx, w, h } = fitCanvas(canvas);
  ctx.clearRect(0, 0, w, h);

  const res = state.detResult;
  const curve = res?.curve || [];
  if (!curve.length) {
    ctx.fillStyle = "#64748b";
    ctx.font = "13px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Click \"Calculate det'(Δ)\" to plot the Selberg t₀ plateau stability curve.", w / 2, h / 2);
    return;
  }

  const pad = { l: 68, r: 20, t: 24, b: 36 };
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;

  const t0s = curve.map((p) => p.t0);
  const tmin = t0s[0], tmax = t0s[t0s.length - 1];

  // Focus y-range around plateau value so small variations are clearly visible (clip extreme boundary blowup)
  const centerDet = res.summary?.det ?? curve[Math.floor(curve.length / 2)].det_corr;
  const finiteDets = [];
  curve.forEach((p) => {
    if (p.det_corr != null && Number.isFinite(p.det_corr)) finiteDets.push(p.det_corr);
    if (p.det_raw != null && Number.isFinite(p.det_raw)) finiteDets.push(p.det_raw);
  });
  finiteDets.sort((a, b) => a - b);
  let ymin = finiteDets[0];
  let ymax = finiteDets[finiteDets.length - 1];
  if (centerDet != null && Number.isFinite(centerDet) && centerDet > 0) {
    // Keep y-window within reasonable band around the plateau if tails explode
    const loCap = Math.min(ymin, centerDet * 0.98);
    const hiCap = Math.min(ymax, centerDet * 1.15);
    ymin = Math.max(loCap, centerDet * 0.85);
    ymax = Math.max(hiCap, centerDet * 1.005);
    // If all points are very flat around plateau, zoom in cleanly around actual min/max
    const innerVals = finiteDets.filter((v) => v >= centerDet * 0.85 && v <= centerDet * 1.15);
    if (innerVals.length >= 4) {
      const iMin = Math.min(...innerVals);
      const iMax = Math.max(...innerVals);
      const span = Math.max(iMax - iMin, Math.abs(centerDet) * 1e-6);
      ymin = iMin - span * 0.15;
      ymax = iMax + span * 0.15;
    }
  }
  if (!(ymax > ymin)) { ymin -= 1; ymax += 1; }

  const xPx = (t) => pad.l + ((t - tmin) / (tmax - tmin || 1)) * pw;
  const yPx = (v) => pad.t + ((ymax - v) / (ymax - ymin)) * ph;

  // Grid & Y labels
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.fillStyle = "#94a3b8";
  ctx.font = "10px monospace";
  ctx.textAlign = "right";
  const spanY = ymax - ymin;
  const prec = spanY < 1e-4 ? 7 : (spanY < 1e-2 ? 5 : (spanY < 0.2 ? 4 : 3));
  for (let k = 0; k <= 5; k++) {
    const val = ymin + (k / 5) * spanY;
    const py = yPx(val);
    ctx.beginPath(); ctx.moveTo(pad.l, py); ctx.lineTo(w - pad.r, py); ctx.stroke();
    ctx.fillText(val.toFixed(prec), pad.l - 6, py + 3);
  }

  // Plateau vertical marker t0*
  const tStar = res.summary?.t0;
  if (tStar != null && tStar >= tmin && tStar <= tmax) {
    const px = xPx(tStar);
    ctx.strokeStyle = "rgba(34, 197, 94, 0.7)";
    ctx.setLineDash([4, 4]);
    ctx.beginPath(); ctx.moveTo(px, pad.t); ctx.lineTo(px, h - pad.b); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = "#86efac";
    ctx.textAlign = "left";
    ctx.fillText(`t₀*=${tStar.toFixed(4)}`, Math.min(px + 5, w - pad.r - 70), pad.t + 12);
  }

  // Clip plot area for curves
  ctx.save();
  ctx.beginPath();
  ctx.rect(pad.l, pad.t, pw, ph);
  ctx.clip();

  // Raw (uncorrected) curve (dashed amber)
  ctx.beginPath();
  let started = false;
  curve.forEach((p) => {
    if (p.det_raw == null || !Number.isFinite(p.det_raw)) return;
    const px = xPx(p.t0), py = yPx(p.det_raw);
    if (!started) { ctx.moveTo(px, py); started = true; }
    else ctx.lineTo(px, py);
  });
  ctx.strokeStyle = "#f59e0b";
  ctx.lineWidth = 1.6;
  ctx.setLineDash([5, 4]);
  ctx.stroke();
  ctx.setLineDash([]);

  // Tail-corrected curve (solid blue)
  ctx.beginPath();
  started = false;
  curve.forEach((p) => {
    if (p.det_corr == null || !Number.isFinite(p.det_corr)) return;
    const px = xPx(p.t0), py = yPx(p.det_corr);
    if (!started) { ctx.moveTo(px, py); started = true; }
    else ctx.lineTo(px, py);
  });
  ctx.strokeStyle = "#3b82f6";
  ctx.lineWidth = 2.1;
  ctx.stroke();

  // Highlight selected point (t0*, det)
  if (tStar != null && res.summary?.det != null) {
    ctx.beginPath();
    ctx.arc(xPx(tStar), yPx(res.summary.det), 4.5, 0, Math.PI * 2);
    ctx.fillStyle = "#22c55e";
    ctx.fill();
    ctx.strokeStyle = "#080c12";
    ctx.lineWidth = 1.5;
    ctx.stroke();
  }
  ctx.restore();

  // X axis labels
  ctx.fillStyle = "#94a3b8";
  ctx.textAlign = "center";
  for (let k = 0; k <= 5; k++) {
    const tv = tmin + (k / 5) * (tmax - tmin);
    ctx.fillText(tv.toFixed(3), xPx(tv), h - 12);
  }

  // Inline Legend (top-right)
  ctx.font = "10.5px sans-serif";
  ctx.textAlign = "right";
  ctx.fillStyle = "#60a5fa";
  ctx.fillText("— Tail-corrected", w - pad.r - 4, pad.t + 12);
  ctx.fillStyle = "#fbbf24";
  ctx.fillText("-- Uncorrected", w - pad.r - 4, pad.t + 26);
}

function onDetHover(e) {
  const curve = state.detResult?.curve || [];
  if (!curve.length) return;
  const rect = $("detCanvas").getBoundingClientRect();
  const mx = e.clientX - rect.left;
  const padL = 68, padR = 20;
  const pw = rect.width - padL - padR;
  const tmin = curve[0].t0, tmax = curve[curve.length - 1].t0;
  const targetT = tmin + ((mx - padL) / (pw || 1)) * (tmax - tmin);
  const best = curve.reduce((a, b) => (Math.abs(b.t0 - targetT) < Math.abs(a.t0 - targetT) ? b : a));
  $("detHoverInfo").textContent =
    `t₀ = ${best.t0.toFixed(4)} · tail-corr = ${best.det_corr?.toFixed(8) ?? "—"} · raw = ${best.det_raw?.toFixed(8) ?? "—"} · weyl_tail = ${best.weyl_tail.toExponential(2)}`;
}

init();
