import {
  fitCGCDMInBrowser,
  parseExpressionTable,
  simulatePerturbation,
} from "./cgcdm_engine.js";

const state = {
  bundles: new Map(),
  currentBundle: null,
  tfPriors: null,
  lastResult: null,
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

function renderPCAPlot(bundle, res) {
  const stagePalette = ["#64748b", "#38bdf8", "#a78bfa", "#fbbf24", "#34d399"];
  const stages = Array.from(new Set(bundle.bg_cells.stage));
  const traces = [];

  // Background trajectory manifold by stage/lineage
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
      marker: { size: 5.5, opacity: 0.35, color: stagePalette[idx % stagePalette.length] },
      hoverinfo: "name",
    });
  });

  // Shift line segments (amplified visually if tiny so direction is unmistakable while hover shows exact shift)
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
    line: { color: "rgba(239, 68, 68, 0.55)", width: 1.4 },
    hoverinfo: "skip",
  });

  traces.push({
    x: tipX, y: tipY, mode: "markers", type: "scatter", name: "Perturbed state",
    marker: { size: 6.5, color: "#ef4444", line: { color: "#fff", width: 0.6 } },
    hoverinfo: "skip",
  });

  const pertTitle = res.perturbations.map(p => `${p.gene} (${p.mode.toUpperCase()})`).join(" + ");
  Plotly.newPlot("pca-plot", traces, {
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(18,26,48,0.4)",
    font: { color: "#e2e8f0", size: 11 },
    title: { text: pertTitle, font: { size: 13, color: "#f8fafc" } },
    margin: { l: 46, r: 14, t: 36, b: 42 },
    xaxis: { title: `PC1 (${(bundle.pca.var_ratio[0] * 100).toFixed(1)}%)`, gridcolor: "#1e2c4f", zerolinecolor: "#334155" },
    yaxis: { title: `PC2 (${(bundle.pca.var_ratio[1] * 100).toFixed(1)}%)`, gridcolor: "#1e2c4f", zerolinecolor: "#334155" },
    legend: { orientation: "h", y: -0.22, font: { size: 10 } },
  }, { responsive: true, displayModeBar: false });
}

function renderDEGPlot(res) {
  const topUp = res.topUp.slice(0, 10).reverse();
  const topDn = res.topDown.slice(0, 10);
  const combined = [...topDn, ...topUp];

  const trace = {
    x: combined.map(d => d.shift),
    y: combined.map(d => d.gene),
    type: "bar",
    orientation: "h",
    marker: {
      color: combined.map(d => d.shift >= 0 ? "#10b981" : "#ef4444"),
    },
    hovertemplate: "<b>%{y}</b><br>Predicted &Delta;: %{x:+.4f}<extra></extra>",
  };

  Plotly.newPlot("deg-plot", [trace], {
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(18,26,48,0.4)",
    font: { color: "#e2e8f0", size: 11 },
    margin: { l: 78, r: 18, t: 18, b: 42 },
    xaxis: { title: "Mean Predicted Expression Shift (log1p CP10K)", gridcolor: "#1e2c4f", zerolinecolor: "#64748b" },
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

// Boot application
loadAtlas("mouse_heart_multiome").catch(err => {
  atlasSubtitle.textContent = `Load error: ${err.message}`;
});
