import {
  fitCGCDMInBrowser,
  parseExpressionTable,
  screenAllTFs,
  simulatePerturbation,
} from "./cgcdm_engine.js";

const state = {
  bundles: new Map(),
  currentBundle: null,
  tfPriors: null,
  lastResult: null,
  lastScreen: null,
  screenSubtab: "ko",
  perts: [],
};

// DOM Elements
const atlasSelect = document.getElementById("atlas-select");
const atlasSubtitle = document.getElementById("atlas-subtitle");
const presetContainer = document.getElementById("preset-container");
const pertListEl = document.getElementById("pert-list");
const addPertBtn = document.getElementById("add-pert-btn");
const foldSlider = document.getElementById("fold-slider");
const foldVal = document.getElementById("fold-val");
const roundsSlider = document.getElementById("rounds-slider");
const roundsVal = document.getElementById("rounds-val");
const dampingSlider = document.getElementById("damping-slider");
const dampingVal = document.getElementById("damping-val");
const atacToggle = document.getElementById("atac-toggle");
const runBtn = document.getElementById("run-btn");
const degSearch = document.getElementById("deg-search");
const degTbody = document.getElementById("deg-tbody");

// Tab Switching
document.querySelectorAll(".tab-btn").forEach(btn => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".tab-btn").forEach(b => b.classList.remove("active"));
    document.querySelectorAll(".tab-panel").forEach(p => p.classList.remove("active"));
    btn.classList.add("active");
    document.getElementById(`tab-${btn.dataset.tab}`).classList.add("active");
    if (btn.dataset.tab === "screen" && state.currentBundle && !state.lastScreen) {
      runFullAtlasScreen();
    }
  });
});

// Sliders live readout
foldSlider.addEventListener("input", () => { foldVal.textContent = `${Number(foldSlider.value).toFixed(1)}×`; });
roundsSlider.addEventListener("input", () => { roundsVal.textContent = roundsSlider.value; });
dampingSlider.addEventListener("input", () => { dampingVal.textContent = Number(dampingSlider.value).toFixed(2); });

async function loadAtlas(atlasId) {
  if (state.bundles.has(atlasId)) {
    activateBundle(state.bundles.get(atlasId));
    return;
  }
  atlasSubtitle.textContent = `Loading ${atlasId}...`;
  const resp = await fetch(`data/${atlasId}.json`);
  if (!resp.ok) throw new Error(`Failed to fetch data/${atlasId}.json`);
  const bundle = await resp.json();
  state.bundles.set(atlasId, bundle);
  activateBundle(bundle);
}

function activateBundle(bundle) {
  state.currentBundle = bundle;
  atlasSubtitle.textContent = bundle.subtitle;
  atacToggle.checked = Boolean(bundle.has_atac);
  atacToggle.disabled = !bundle.has_atac;

  // Render quick presets
  presetContainer.innerHTML = "";
  for (const pr of bundle.presets || []) {
    const btn = document.createElement("button");
    btn.className = "preset-chip";
    btn.textContent = pr.label;
    btn.addEventListener("click", () => {
      state.perts = pr.perts.map(x => ({ gene: x.gene, mode: x.mode }));
      renderPertBuilder();
      runCurrentSimulation();
    });
    presetContainer.appendChild(btn);
  }

  // Load first preset by default
  if (bundle.presets && bundle.presets.length > 0) {
    state.perts = bundle.presets[0].perts.map(x => ({ gene: x.gene, mode: x.mode }));
  } else if (bundle.tfs.length > 0) {
    state.perts = [{ gene: bundle.tfs[0].gene, mode: "ko" }];
  }
  state.lastScreen = null;
  syncScreenControls(bundle);
  renderPertBuilder();
  runCurrentSimulation();
}

function renderPertBuilder() {
  const bundle = state.currentBundle;
  if (!bundle) return;
  pertListEl.innerHTML = "";

  state.perts.forEach((p, idx) => {
    const row = document.createElement("div");
    row.className = "pert-builder-row";

    const selGene = document.createElement("select");
    for (const tf of bundle.tfs) {
      const opt = document.createElement("option");
      opt.value = tf.gene;
      opt.textContent = `${tf.gene} (${tf.n_targets} targets)`;
      if (tf.gene === p.gene) opt.selected = true;
      selGene.appendChild(opt);
    }
    selGene.addEventListener("change", () => { state.perts[idx].gene = selGene.value; });

    const selMode = document.createElement("select");
    for (const m of [["ko", "KO (0)"], ["oe", "OE (5×)"]]) {
      const opt = document.createElement("option");
      opt.value = m[0];
      opt.textContent = m[1];
      if (m[0] === p.mode) opt.selected = true;
      selMode.appendChild(opt);
    }
    selMode.addEventListener("change", () => { state.perts[idx].mode = selMode.value; });

    const delBtn = document.createElement("button");
    delBtn.className = "btn-icon";
    delBtn.textContent = "×";
    delBtn.title = "Remove TF";
    delBtn.disabled = state.perts.length <= 1;
    delBtn.addEventListener("click", () => {
      if (state.perts.length > 1) {
        state.perts.splice(idx, 1);
        renderPertBuilder();
      }
    });

    row.appendChild(selGene);
    row.appendChild(selMode);
    row.appendChild(delBtn);
    pertListEl.appendChild(row);
  });
}

addPertBtn.addEventListener("click", () => {
  const bundle = state.currentBundle;
  if (!bundle || state.perts.length >= 3) return;
  const used = new Set(state.perts.map(p => p.gene));
  const nextTf = bundle.tfs.find(t => !used.has(t.gene)) || bundle.tfs[0];
  state.perts.push({ gene: nextTf.gene, mode: "oe" });
  renderPertBuilder();
});

function runCurrentSimulation() {
  const bundle = state.currentBundle;
  if (!bundle || state.perts.length === 0) return;

  const res = simulatePerturbation(bundle, state.perts, {
    fold: Number(foldSlider.value),
    rounds: Number(roundsSlider.value),
    damping: Number(dampingSlider.value),
    useChromatinGate: atacToggle.checked,
  });
  state.lastResult = res;

  // Update KPI Cards
  document.getElementById("kpi-axis-label").textContent = bundle.axis_name;
  const axisEl = document.getElementById("kpi-axis-val");
  axisEl.textContent = `${res.axisShift >= 0 ? "+" : ""}${res.axisShift.toFixed(4)}`;
  axisEl.className = `kpi-val ${res.axisShift >= 0 ? "pos" : "neg"}`;
  document.getElementById("kpi-axis-sub").textContent =
    res.axisShift >= 0 ? `Direction: ${bundle.axis_pos_label}` : `Direction: ${bundle.axis_neg_label}`;

  document.getElementById("kpi-active-val").textContent = res.activeDownstream.toLocaleString();
  document.getElementById("kpi-gate-val").textContent = bundle.has_atac && atacToggle.checked
    ? `${res.gatedActivePct.toFixed(1)}%` : "OFF (scRNA)";
  document.getElementById("kpi-time-val").textContent = `${res.elapsedMs.toFixed(1)} ms`;

  renderPCAPlot(bundle, res);
  renderDEGPlot(res);
  renderDEGTable(res, degSearch.value.trim().toLowerCase());
}

// Monochrome B&W Theme Helper (Light B&W default <-> Dark B&W invert)
function isDarkMono() {
  return document.documentElement.getAttribute("data-theme") === "dark";
}

function monoPlotTheme() {
  if (isDarkMono()) {
    return {
      paper: "#0a0a0a",
      plot: "#000000",
      font: "#f5f5f5",
      grid: "#222222",
      zero: "#525252",
      stages: ["#525252", "#858585", "#b8b8b8", "#3f3f3f", "#d4d4d4"],
      vectorLine: "rgba(255, 255, 255, 0.72)",
      vectorTip: "#ffffff",
      vectorTipLine: "#000000",
      upFill: "#f5f5f5",
      upLine: "#ffffff",
      dnFill: "#1a1a1a",
      dnLine: "#e5e5e5",
      koFill: "#f5f5f5",
      oeFill: "#737373",
      barBorder: "#e5e5e5",
    };
  }
  return {
    paper: "#ffffff",
    plot: "#fafafa",
    font: "#0a0a0a",
    grid: "#e5e5e5",
    zero: "#737373",
    stages: ["#bdbdbd", "#8a8a8a", "#525252", "#d4d4d4", "#333333"],
    vectorLine: "rgba(10, 10, 10, 0.68)",
    vectorTip: "#0a0a0a",
    vectorTipLine: "#ffffff",
    upFill: "#111111",
    upLine: "#000000",
    dnFill: "#e5e5e5",
    dnLine: "#171717",
    koFill: "#111111",
    oeFill: "#737373",
    barBorder: "#111111",
  };
}

const themeToggleBtn = document.getElementById("theme-toggle-btn");
if (themeToggleBtn) {
  themeToggleBtn.addEventListener("click", () => {
    const nextDark = !isDarkMono();
    if (nextDark) {
      document.documentElement.setAttribute("data-theme", "dark");
      themeToggleBtn.textContent = "Light B&W";
    } else {
      document.documentElement.removeAttribute("data-theme");
      themeToggleBtn.textContent = "Dark B&W";
    }
    if (state.currentBundle && state.lastResult) {
      renderPCAPlot(state.currentBundle, state.lastResult);
      renderDEGPlot(state.lastResult);
    }
    if (state.lastScreen) {
      renderScreenBarPlot("screen-ko-plot", state.lastScreen.koResults.slice(0, 12), "ko", "KO");
      renderScreenBarPlot("screen-oe-plot", state.lastScreen.oeResults.slice(0, 12), "oe", "OE");
    }
  });
}

function renderPCAPlot(bundle, res) {
  const th = monoPlotTheme();
  const stageSymbols = ["circle", "diamond", "square", "triangle-up", "cross"];
  const stages = Array.from(new Set(bundle.bg_cells.stage));
  const traces = [];

  // Background trajectory manifold by stage/lineage (grayscale + distinct marker symbols)
  stages.forEach((st, idx) => {
    const xs = [], ys = [];
    for (let i = 0; i < bundle.bg_cells.stage.length; i++) {
      if (bundle.bg_cells.stage[i] === st) {
        xs.push(bundle.bg_cells.x[i]);
        ys.push(bundle.bg_cells.y[i]);
      }
    }
    traces.push({
      x: xs, y: ys, mode: "markers", type: "scatter", name: st,
      marker: {
        size: 5.5,
        opacity: 0.45,
        color: th.stages[idx % th.stages.length],
        symbol: stageSymbols[idx % stageSymbols.length],
      },
      hoverinfo: "name",
    });
  });

  // Shift line segments
  const N = bundle.seed_cells.x.length;
  let meanMag = 0.0;
  for (let i = 0; i < N; i++) meanMag += Math.hypot(res.dxArr[i], res.dyArr[i]);
  meanMag /= N;
  const xSpan = Math.max(...bundle.bg_cells.x) - Math.min(...bundle.bg_cells.x) || 1.0;
  const visScale = meanMag > 1e-6 ? Math.min(8.0, Math.max(1.0, (0.08 * xSpan) / meanMag)) : 1.0;

  const lineX = [], lineY = [], tipX = [], tipY = [];
  const step = Math.max(1, Math.floor(N / 70));
  for (let i = 0; i < N; i += step) {
    const x0 = bundle.seed_cells.x[i], y0 = bundle.seed_cells.y[i];
    const x1 = x0 + res.dxArr[i] * visScale, y1 = y0 + res.dyArr[i] * visScale;
    lineX.push(x0, x1, null);
    lineY.push(y0, y1, null);
    tipX.push(x1);
    tipY.push(y1);
  }

  traces.push({
    x: lineX, y: lineY, mode: "lines", type: "scatter", name: `Shift vectors (${visScale.toFixed(1)}× vis)`,
    line: { color: th.vectorLine, width: 1.4 },
    hoverinfo: "skip",
  });

  traces.push({
    x: tipX, y: tipY, mode: "markers", type: "scatter", name: "Perturbed state",
    marker: { size: 6.5, color: th.vectorTip, line: { color: th.vectorTipLine, width: 0.9 } },
    hoverinfo: "skip",
  });

  const pertTitle = res.perturbations.map(p => `${p.gene} (${p.mode.toUpperCase()})`).join(" + ");
  Plotly.newPlot("pca-plot", traces, {
    paper_bgcolor: th.paper,
    plot_bgcolor: th.plot,
    font: { color: th.font, size: 11 },
    title: { text: pertTitle, font: { size: 13, color: th.font } },
    margin: { l: 46, r: 14, t: 36, b: 42 },
    xaxis: { title: `PC1 (${(bundle.pca.var_ratio[0] * 100).toFixed(1)}%)`, gridcolor: th.grid, zerolinecolor: th.zero },
    yaxis: { title: `PC2 (${(bundle.pca.var_ratio[1] * 100).toFixed(1)}%)`, gridcolor: th.grid, zerolinecolor: th.zero },
    legend: { orientation: "h", y: -0.22, font: { size: 10 } },
  }, { responsive: true, displayModeBar: false });
}

function renderDEGPlot(res) {
  const th = monoPlotTheme();
  const topUp = res.topUp.slice(0, 10).reverse();
  const topDn = res.topDown.slice(0, 10);
  const combined = [...topDn, ...topUp];

  const trace = {
    x: combined.map(d => d.shift),
    y: combined.map(d => d.gene),
    type: "bar",
    orientation: "h",
    marker: {
      color: combined.map(d => d.shift >= 0 ? th.upFill : th.dnFill),
      line: {
        color: combined.map(d => d.shift >= 0 ? th.upLine : th.dnLine),
        width: 1.2,
      },
    },
    hovertemplate: "<b>%{y}</b><br>Predicted &Delta;: %{x:+.4f}<extra></extra>",
  };

  Plotly.newPlot("deg-plot", [trace], {
    paper_bgcolor: th.paper,
    plot_bgcolor: th.plot,
    font: { color: th.font, size: 11 },
    margin: { l: 78, r: 18, t: 18, b: 42 },
    xaxis: { title: "Mean Predicted Expression Shift (log1p CP10K)", gridcolor: th.grid, zerolinecolor: th.zero },
    yaxis: { automargin: true },
  }, { responsive: true, displayModeBar: false });
}

function renderDEGTable(res, query = "") {
  const filtered = query
    ? res.downstream.filter(d => d.gene.toLowerCase().includes(query))
    : res.downstream;

  degTbody.innerHTML = filtered.slice(0, 120).map((d, idx) => `
    <tr>
      <td>${idx + 1}</td>
      <td><strong>${d.gene}</strong></td>
      <td><span class="pill ${d.shift >= 0 ? "pill-up" : "pill-dn"}">${d.shift >= 0 ? "UP" : "DOWN"}</span></td>
      <td class="${d.shift >= 0 ? "pos" : "neg"}"><strong>${d.shift >= 0 ? "+" : ""}${d.shift.toFixed(4)}</strong></td>
      <td>${d.baselineMean.toFixed(3)}</td>
      <td><span class="pill pill-gate">&lambda; = ${d.gateLambda.toFixed(2)}</span></td>
    </tr>
  `).join("");
}

degSearch.addEventListener("input", () => {
  if (state.lastResult) renderDEGTable(state.lastResult, degSearch.value.trim().toLowerCase());
});

runBtn.addEventListener("click", runCurrentSimulation);
atacToggle.addEventListener("change", runCurrentSimulation);
atlasSelect.addEventListener("change", () => loadAtlas(atlasSelect.value));

// Download DEG CSV
document.getElementById("download-csv-btn").addEventListener("click", () => {
  if (!state.lastResult) return;
  const header = "rank,gene,direction,predicted_shift_log1p_cp10k,baseline_mean,cis_atac_gate_lambda\n";
  const body = state.lastResult.downstream.map((d, i) =>
    `${i + 1},${d.gene},${d.shift >= 0 ? "UP" : "DOWN"},${d.shift.toFixed(6)},${d.baselineMean.toFixed(4)},${d.gateLambda.toFixed(2)}`
  ).join("\n");
  const blob = new Blob([header + body], { type: "text/csv" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  const tag = state.lastResult.perturbations.map(p => `${p.gene}_${p.mode}`).join("__");
  a.href = url; a.download = `CG_CDM_${state.currentBundle.id}_${tag}.csv`;
  a.click(); URL.revokeObjectURL(url);
});

// Export current model JSON bundle
document.getElementById("download-model-btn").addEventListener("click", () => {
  if (!state.currentBundle) return;
  const clean = { ...state.currentBundle };
  delete clean._adj;
  const blob = new Blob([JSON.stringify(clean)], { type: "application/json" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = `${state.currentBundle.id}_cgcdm_bundle.json`;
  a.click(); URL.revokeObjectURL(url);
});

/* ==================== TAB 2: BYOD UPLOAD & IN-BROWSER FIT ==================== */
const dropzone = document.getElementById("dropzone");
const fileInput = document.getElementById("file-input");
const statusBox = document.getElementById("byod-status-box");
const progressBar = document.getElementById("byod-progress");
const statusText = document.getElementById("byod-status-text");

document.getElementById("browse-btn").addEventListener("click", () => fileInput.click());
dropzone.addEventListener("dragover", e => { e.preventDefault(); dropzone.classList.add("dragover"); });
dropzone.addEventListener("dragleave", () => dropzone.classList.remove("dragover"));
dropzone.addEventListener("drop", e => {
  e.preventDefault();
  dropzone.classList.remove("dragover");
  if (e.dataTransfer.files.length > 0) handleUploadedFile(e.dataTransfer.files[0]);
});
fileInput.addEventListener("change", () => {
  if (fileInput.files.length > 0) handleUploadedFile(fileInput.files[0]);
});

async function ensurePriors() {
  if (!state.tfPriors) {
    const r = await fetch("data/tf_priors_compact.json");
    state.tfPriors = await r.json();
  }
  return state.tfPriors;
}

function setProgress(msg, pct) {
  statusBox.style.display = "block";
  progressBar.style.width = `${pct}%`;
  statusText.textContent = msg;
}

async function processCSVText(text, name) {
  try {
    setProgress("Loading curated Mouse + Human TF priors...", 5);
    const priors = await ensurePriors();
    await new Promise(r => setTimeout(r, 30));

    setProgress(`Parsing ${name}...`, 10);
    const parsed = parseExpressionTable(text);
    const customRaw = document.getElementById("byod-custom-tfs").value.trim();
    const customTFList = customRaw ? customRaw.split(",").map(s => s.trim()).filter(Boolean) : null;

    const bundle = fitCGCDMInBrowser(parsed, priors, {
      datasetName: name,
      useStressControl: document.getElementById("byod-stress-toggle").checked,
      useSignedPrior: document.getElementById("byod-prior-toggle").checked,
      customTFList,
      onProgress: setProgress,
    });

    // Register & switch directly into Perturbation Studio!
    state.bundles.set("custom_uploaded", bundle);
    let opt = atlasSelect.querySelector('option[value="custom_uploaded"]');
    if (!opt) {
      opt = document.createElement("option");
      opt.value = "custom_uploaded";
      atlasSelect.appendChild(opt);
    }
    opt.textContent = `Uploaded: ${name}`;
    atlasSelect.value = "custom_uploaded";
    activateBundle(bundle);

    setTimeout(() => {
      document.querySelector('.tab-btn[data-tab="studio"]').click();
    }, 350);
  } catch (err) {
    setProgress(`Error: ${err.message}`, 0);
  }
}

async function handleUploadedFile(file) {
  const text = await file.text();
  if (file.name.endsWith(".json")) {
    try {
      const bundle = JSON.parse(text);
      if (!bundle.genes || !bundle.W_sparse) throw new Error("Invalid CG-CDM JSON bundle.");
      const id = bundle.id || "custom_json";
      state.bundles.set(id, bundle);
      let opt = atlasSelect.querySelector(`option[value="${id}"]`);
      if (!opt) {
        opt = document.createElement("option");
        opt.value = id;
        atlasSelect.appendChild(opt);
      }
      opt.textContent = `Loaded JSON: ${bundle.title || file.name}`;
      atlasSelect.value = id;
      activateBundle(bundle);
      document.querySelector('.tab-btn[data-tab="studio"]').click();
    } catch (err) {
      setProgress(`JSON Error: ${err.message}`, 0);
    }
  } else {
    await processCSVText(text, file.name);
  }
}

document.getElementById("load-demo-csv-btn").addEventListener("click", async () => {
  setProgress("Fetching bundled 300-cell Cardiac Demo CSV...", 5);
  const resp = await fetch("data/demo_cardiac_upload.csv");
  const text = await resp.text();
  await processCSVText(text, "demo_cardiac_upload.csv");
});

/* ==================== TAB 2: SCREEN ALL TFs (AUTO-DISCOVERY) ==================== */
const screenDirMode = document.getElementById("screen-dir-mode");
const screenBuiltinBox = document.getElementById("screen-builtin-box");
const screenTransitionBox = document.getElementById("screen-transition-box");
const screenFlipToggle = document.getElementById("screen-flip-toggle");
const screenSourceStage = document.getElementById("screen-source-stage");
const screenTargetStage = document.getElementById("screen-target-stage");
const runScreenBtn = document.getElementById("run-screen-btn");
const downloadScreenCsvBtn = document.getElementById("download-screen-csv-btn");
const screenSearch = document.getElementById("screen-search");
const screenThead = document.getElementById("screen-thead");
const screenTbody = document.getElementById("screen-tbody");
const screenAtlasSubtitle = document.getElementById("screen-atlas-subtitle");

function syncScreenControls(bundle) {
  screenAtlasSubtitle.textContent = `Active model: ${bundle.title} (${bundle.tfs.length} testable TFs)`;
  const stages = bundle.stage_means ? Object.keys(bundle.stage_means) : [];
  screenSourceStage.innerHTML = "";
  screenTargetStage.innerHTML = "";
  for (const st of stages) {
    const o1 = document.createElement("option");
    o1.value = st; o1.textContent = st;
    screenSourceStage.appendChild(o1);
    const o2 = document.createElement("option");
    o2.value = st; o2.textContent = st;
    screenTargetStage.appendChild(o2);
  }
  const hasStages = stages.length >= 2;
  const transOpt = screenDirMode.querySelector('option[value="transition"]');
  if (transOpt) transOpt.disabled = !hasStages;
  if (hasStages) {
    // Default Source -> Target: e.g. E16.5 -> E8.5 or Myeloid -> Lymphoid
    screenSourceStage.value = stages[stages.length - 1];
    screenTargetStage.value = stages[0];
  } else {
    screenDirMode.value = "builtin";
    screenBuiltinBox.style.display = "block";
    screenTransitionBox.style.display = "none";
  }
  downloadScreenCsvBtn.disabled = true;
}

screenDirMode.addEventListener("change", () => {
  const isTrans = screenDirMode.value === "transition";
  screenBuiltinBox.style.display = isTrans ? "none" : "block";
  screenTransitionBox.style.display = isTrans ? "block" : "none";
});

document.querySelectorAll(".subtab-btn").forEach(btn => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".subtab-btn").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
    state.screenSubtab = btn.dataset.subtab;
    if (state.lastScreen) renderScreenTable(state.lastScreen, screenSearch.value.trim().toLowerCase());
  });
});

screenSearch.addEventListener("input", () => {
  if (state.lastScreen) renderScreenTable(state.lastScreen, screenSearch.value.trim().toLowerCase());
});

function runFullAtlasScreen() {
  const bundle = state.currentBundle;
  if (!bundle) return;

  const directionConfig = {
    mode: screenDirMode.value,
    flip: screenFlipToggle.checked,
    sourceStage: screenSourceStage.value,
    targetStage: screenTargetStage.value,
  };

  runScreenBtn.disabled = true;
  runScreenBtn.textContent = "Screening All TFs...";
  setTimeout(() => {
    const res = screenAllTFs(bundle, {
      directionConfig,
      fold: Number(foldSlider.value),
      rounds: Number(roundsSlider.value),
      damping: Number(dampingSlider.value),
      useChromatinGate: atacToggle.checked,
    });
    state.lastScreen = res;
    runScreenBtn.disabled = false;
    runScreenBtn.textContent = "Screen All TFs Now (KO + OE + Combos)";
    downloadScreenCsvBtn.disabled = false;

    // Update KPI cards
    document.getElementById("skpi-ntfs").textContent = `${res.nTFsScreened} TFs`;
    document.getElementById("skpi-dir-label").textContent = res.directionLabel;

    const topK = res.koResults[0];
    const topO = res.oeResults[0];
    const bestSingle = (!topO || (topK && topK.axisShift >= topO.axisShift)) ? topK : topO;
    if (bestSingle) {
      document.getElementById("skpi-top-single").textContent = `${bestSingle.gene} ${bestSingle.mode.toUpperCase()}`;
      document.getElementById("skpi-top-single-sub").textContent = `Shift: ${bestSingle.axisShift >= 0 ? "+" : ""}${bestSingle.axisShift.toFixed(4)} (${bestSingle.activeTargets} targets)`;
    }

    const topC = res.comboResults[0];
    if (topC) {
      document.getElementById("skpi-top-combo").textContent = topC.label;
      document.getElementById("skpi-top-combo-sub").textContent = `Shift: ${topC.axisShift >= 0 ? "+" : ""}${topC.axisShift.toFixed(4)} (${topC.gainOverSingle.toFixed(2)}× best single)`;
    }

    document.getElementById("skpi-polar").textContent = `${res.polarityConsistentPct.toFixed(1)}%`;
    document.getElementById("skpi-time").textContent = `Completed in ${(res.elapsedMs / 1000).toFixed(2)}s`;

    renderScreenBarPlot("screen-ko-plot", res.koResults.slice(0, 12), "ko", "KO");
    renderScreenBarPlot("screen-oe-plot", res.oeResults.slice(0, 12), "oe", "OE");
    renderScreenTable(res, screenSearch.value.trim().toLowerCase());
  }, 20);
}

runScreenBtn.addEventListener("click", runFullAtlasScreen);

function renderScreenBarPlot(domId, items, kind, modeTag) {
  const th = monoPlotTheme();
  const rev = items.slice().reverse();
  const activeFill = kind === "ko" ? th.koFill : th.oeFill;
  Plotly.newPlot(domId, [{
    x: rev.map(r => r.axisShift),
    y: rev.map(r => r.gene),
    type: "bar",
    orientation: "h",
    marker: {
      color: rev.map(r => r.axisShift >= 0 ? activeFill : th.dnFill),
      line: { color: th.barBorder, width: 1.0 },
    },
    hovertemplate: `<b>%{y} (${modeTag})</b><br>Target Shift: %{x:+.4f}<extra></extra>`,
  }], {
    paper_bgcolor: th.paper,
    plot_bgcolor: th.plot,
    font: { color: th.font, size: 11 },
    margin: { l: 74, r: 16, t: 12, b: 38 },
    xaxis: { title: "Predicted Shift Toward Goal State", gridcolor: th.grid, zerolinecolor: th.zero },
    yaxis: { automargin: true },
  }, { responsive: true, displayModeBar: false });
}

function jumpToStudioWithPerts(perts) {
  state.perts = perts.map(p => ({ gene: p.gene, mode: p.mode }));
  renderPertBuilder();
  runCurrentSimulation();
  document.querySelector('.tab-btn[data-tab="studio"]').click();
}

function renderScreenTable(res, query = "") {
  const sub = state.screenSubtab;
  if (sub === "combo") {
    screenThead.innerHTML = `
      <tr>
        <th>Rank</th>
        <th>Combinatorial Cocktail</th>
        <th>Type</th>
        <th>Predicted Shift</th>
        <th>Gain vs. Best Single</th>
        <th>Top Up / Down Gene</th>
        <th>Action</th>
      </tr>`;
    const rows = query
      ? res.comboResults.filter(r => r.label.toLowerCase().includes(query))
      : res.comboResults;
    screenTbody.innerHTML = rows.map((r, i) => `
      <tr>
        <td>${i + 1}</td>
        <td><strong>${r.label}</strong></td>
        <td><span class="pill pill-combo">${r.kind}</span></td>
        <td class="${r.axisShift >= 0 ? "pos" : "neg"}"><strong>${r.axisShift >= 0 ? "+" : ""}${r.axisShift.toFixed(4)}</strong></td>
        <td><span class="pill pill-up">${r.gainOverSingle.toFixed(2)}&times;</span></td>
        <td><span class="pos">${r.topUp}</span> / <span class="neg">${r.topDown}</span></td>
        <td><button class="btn-mini" data-combo-idx="${i}">Simulate &rarr;</button></td>
      </tr>
    `).join("");
    screenTbody.querySelectorAll("button[data-combo-idx]").forEach(b => {
      const r = rows[Number(b.dataset.comboIdx)];
      b.addEventListener("click", () => jumpToStudioWithPerts(r.perts));
    });
    return;
  }

  const list = sub === "ko" ? res.koResults : res.oeResults;
  const rows = query ? list.filter(r => r.gene.toLowerCase().includes(query)) : list;
  screenThead.innerHTML = `
    <tr>
      <th>Rank</th>
      <th>TF Symbol</th>
      <th>Mode</th>
      <th>Predicted Shift</th>
      <th>KO/OE Polarity</th>
      <th>Top Up / Down Target</th>
      <th>Action</th>
    </tr>`;
  screenTbody.innerHTML = rows.slice(0, 100).map((r, i) => `
    <tr>
      <td>${i + 1}</td>
      <td><strong>${r.gene}</strong> <span style="font-size:0.72rem; color:var(--muted);">(${r.nTargets} targets)</span></td>
      <td><span class="pill ${r.mode === "ko" ? "pill-dn" : "pill-up"}">${r.mode.toUpperCase()}</span></td>
      <td class="${r.axisShift >= 0 ? "pos" : "neg"}"><strong>${r.axisShift >= 0 ? "+" : ""}${r.axisShift.toFixed(4)}</strong></td>
      <td><span class="pill ${r.polarConsistent ? "pill-gate" : "pill-dn"}">${r.polarConsistent ? "Consistent" : "Mixed"}</span></td>
      <td><span class="pos">${r.topUp}</span> / <span class="neg">${r.topDown}</span></td>
      <td><button class="btn-mini" data-tf-gene="${r.gene}" data-tf-mode="${r.mode}">Simulate &rarr;</button></td>
    </tr>
  `).join("");
  screenTbody.querySelectorAll("button[data-tf-gene]").forEach(b => {
    b.addEventListener("click", () => jumpToStudioWithPerts([{ gene: b.dataset.tfGene, mode: b.dataset.tfMode }]));
  });
}

downloadScreenCsvBtn.addEventListener("click", () => {
  if (!state.lastScreen) return;
  const r = state.lastScreen;
  const lines = ["category,rank,perturbation,predicted_shift,polarity_or_synergy,active_targets,top_up,top_down"];
  r.koResults.forEach((x, i) => lines.push(`single_ko,${i + 1},${x.gene}_KO,${x.axisShift.toFixed(6)},${x.polarConsistent ? "consistent" : "mixed"},${x.activeTargets},${x.topUp},${x.topDown}`));
  r.oeResults.forEach((x, i) => lines.push(`single_oe,${i + 1},${x.gene}_OE,${x.axisShift.toFixed(6)},${x.polarConsistent ? "consistent" : "mixed"},${x.activeTargets},${x.topUp},${x.topDown}`));
  r.comboResults.forEach((x, i) => lines.push(`combo,${i + 1},"${x.label}",${x.axisShift.toFixed(6)},${x.gainOverSingle.toFixed(3)}x,${x.activeTargets},${x.topUp},${x.topDown}`));
  const blob = new Blob([lines.join("\n")], { type: "text/csv" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = `CG_CDM_FullScreen_${state.currentBundle.id}.csv`;
  a.click(); URL.revokeObjectURL(url);
});

// Boot application
loadAtlas("mouse_heart_multiome").catch(err => {
  atlasSubtitle.textContent = `Load error: ${err.message}`;
});
