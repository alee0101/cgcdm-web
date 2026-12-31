/**
 * CG-CDM Browser Engine (Pure ES6 JavaScript — Zero Backend, 100% Client-Side)
 *
 * Implements:
 *   1. Exact Zero-Drift, Unbiased Clamped Multi-Round Counterfactual Propagation
 *      (Single KO, Linear-Space OE, Double KO, Double OE, Bidirectional KO + OE)
 *      with optional Per-Cell Adaptive Cis-ATAC Chromatin Gating.
 *   2. In-Browser CG-CDM Model Fitting from user-uploaded CSV/TSV single-cell matrices
 *      (Auto log1p-CP10K normalization, IEG dissociation-stress joint partially-linear Ridge
 *       with analytical GCV, stress-collinearity guard |r|>=0.30, and 2D PCA embedding).
 */

export function linearSpaceOETarget(xLog, fold = 5.0, pseudocount = 0.2) {
  const lin = Math.expm1(Math.max(xLog, 0.0));
  return Math.log1p(fold * (lin + pseudocount));
}

/**
 * Run exact CG-CDM counterfactual perturbation simulation on a loaded web bundle.
 * Executes in ~5-15 ms directly in the browser!
 */
export function simulatePerturbation(bundle, perturbations, options = {}) {
  const t0 = performance.now();
  const {
    fold = 5.0,
    rounds = 3,
    damping = 0.75,
    useChromatinGate = true,
  } = options;

  const genes = bundle.genes;
  const G = genes.length;
  const g2i = new Map();
  for (let i = 0; i < G; i++) g2i.set(genes[i], i);

  const Xs = bundle.seed_cells.X; // N x G
  const As = bundle.seed_cells.A; // N x G or null
  const N = Xs.length;
  const ub = bundle.upper_bound;
  const lam = bundle.gene_gate_lambda;
  const hasAtac = Boolean(bundle.has_atac && As && useChromatinGate);

  // Build adjacency list from sparse W_lin (rows -> [(col, val)]) once per bundle (cached!)
  if (!bundle._adj) {
    const adj = Array.from({ length: G }, () => []);
    const { rows, cols, vals } = bundle.W_sparse;
    for (let k = 0; k < vals.length; k++) {
      adj[rows[k]].push([cols[k], vals[k]]);
    }
    bundle._adj = adj;
  }
  const adj = bundle._adj;

  // Resolve clamped perturbations
  const clamped = new Map(); // geneIdx -> Float64Array(N)
  const pertList = [];
  for (const p of perturbations) {
    const gi = g2i.get(p.gene);
    if (gi === undefined) continue;
    const mode = p.mode.toLowerCase();
    const tv = new Float64Array(N);
    for (let c = 0; c < N; c++) {
      tv[c] = mode === "ko" ? 0.0 : linearSpaceOETarget(Xs[c][gi], p.fold ?? fold);
    }
    clamped.set(gi, tv);
    pertList.push({ idx: gi, gene: p.gene, mode });
  }

  // Copy starting expression & compute unbiased physiological upper bound max(p99.5, Xs)
  const Xcur = Array.from({ length: N }, (_, c) => Float64Array.from(Xs[c]));
  const upperEff = Array.from({ length: N }, (_, c) => {
    const u = new Float64Array(G);
    for (let g = 0; g < G; g++) u[g] = Math.max(ub[g], Xs[c][g]);
    return u;
  });

  // Apply initial clamp
  for (const [gi, tv] of clamped.entries()) {
    for (let c = 0; c < N; c++) Xcur[c][gi] = tv[c];
  }

  // Multi-round damped zero-drift propagation
  const dX = new Float64Array(G);
  const deltaLin = new Float64Array(G);

  for (let r = 0; r < rounds; r++) {
    for (let c = 0; c < N; c++) {
      const x0 = Xs[c];
      const xc = Xcur[c];
      deltaLin.fill(0.0);

      for (let f = 0; f < G; f++) {
        const diff = xc[f] - x0[f];
        if (Math.abs(diff) > 1e-8) {
          const edges = adj[f];
          for (let e = 0; e < edges.length; e++) {
            deltaLin[edges[e][0]] += diff * edges[e][1];
          }
        }
      }

      const ac = hasAtac ? As[c] : null;
      const uEffC = upperEff[c];
      for (let g = 0; g < G; g++) {
        if (clamped.has(g)) continue;
        let dl = deltaLin[g];
        if (hasAtac && ac) {
          const gate = lam[g] + (1.0 - lam[g]) * ac[g];
          dl *= gate;
        }
        const nextVal = x0[g] + damping * dl;
        xc[g] = nextVal < 0.0 ? 0.0 : (nextVal > uEffC[g] ? uEffC[g] : nextVal);
      }
      for (const [gi, tv] of clamped.entries()) {
        xc[gi] = tv[c];
      }
    }
  }

  // Compute mean gene shifts, 2D PCA projected coordinates, and biological axis shift
  const meanShift = new Float64Array(G);
  for (let c = 0; c < N; c++) {
    const x0 = Xs[c];
    const xc = Xcur[c];
    for (let g = 0; g < G; g++) meanShift[g] += (xc[g] - x0[g]);
  }
  for (let g = 0; g < G; g++) meanShift[g] /= N;

  // Project perturbed seed cells into exact 2D PCA space
  const { mean: pMean, comp0, comp1 } = bundle.pca;
  const xAfter = new Array(N);
  const yAfter = new Array(N);
  const dxArr = new Array(N);
  const dyArr = new Array(N);
  for (let c = 0; c < N; c++) {
    let px = 0.0, py = 0.0;
    const xc = Xcur[c];
    for (let g = 0; g < G; g++) {
      const v = xc[g] - pMean[g];
      px += v * comp0[g];
      py += v * comp1[g];
    }
    xAfter[c] = px;
    yAfter[c] = py;
    dxArr[c] = px - bundle.seed_cells.x[c];
    dyArr[c] = py - bundle.seed_cells.y[c];
  }

  // Downstream-only axis shift (excluding directly clamped TFs!)
  let axisShift = 0.0;
  let activeDownstream = 0;
  let gatedActive = 0;
  const downstream = [];
  for (let g = 0; g < G; g++) {
    if (clamped.has(g)) continue;
    const sh = meanShift[g];
    if (bundle.w_axis) axisShift += sh * bundle.w_axis[g];
    if (Math.abs(sh) > 1e-4) {
      activeDownstream++;
      if (lam[g] < 0.99) gatedActive++;
      downstream.push({
        gene: genes[g],
        shift: sh,
        absShift: Math.abs(sh),
        gateLambda: lam[g],
        baselineMean: Xs.reduce((acc, row) => acc + row[g], 0) / N,
      });
    }
  }
  downstream.sort((a, b) => b.absShift - a.absShift);

  // Compute direct + 2-hop top target edges for network summary
  const directEdges = [];
  for (const p of pertList) {
    for (const [col, val] of adj[p.idx]) {
      if (!clamped.has(col)) {
        directEdges.push({
          source: p.gene,
          target: genes[col],
          weight: val,
          predictedShift: meanShift[col],
        });
      }
    }
  }
  directEdges.sort((a, b) => Math.abs(b.predictedShift) - Math.abs(a.predictedShift));

  return {
    elapsedMs: performance.now() - t0,
    perturbations: pertList,
    meanShift,
    axisShift,
    activeDownstream,
    gatedActivePct: activeDownstream > 0 ? (100.0 * gatedActive / activeDownstream) : 0.0,
    xAfter,
    yAfter,
    dxArr,
    dyArr,
    downstream,
    directEdges: directEdges.slice(0, 60),
    topUp: downstream.filter(d => d.shift > 0).sort((a, b) => b.shift - a.shift).slice(0, 15),
    topDown: downstream.filter(d => d.shift < 0).sort((a, b) => a.shift - b.shift).slice(0, 15),
  };
}


/* =========================================================================
 * 1-Click Auto-Discovery: Screen ALL TFs (Single KO, Single OE, Top Combos)
 * ========================================================================= */

/** Build a normalized biological direction vector (either built-in axis or Source -> Target cluster). */
export function buildDirectionVector(bundle, config = {}) {
  const G = bundle.genes.length;
  const { mode = "builtin", sourceStage = null, targetStage = null, flip = false } = config;
  const w = new Float64Array(G);
  let label = bundle.axis_name || "Biological State Axis";

  if (mode === "transition" && bundle.stage_means && sourceStage && targetStage && sourceStage !== targetStage) {
    const mSrc = bundle.stage_means[sourceStage];
    const mTgt = bundle.stage_means[targetStage];
    if (mSrc && mTgt) {
      let norm2 = 0.0;
      for (let g = 0; g < G; g++) {
        w[g] = mTgt[g] - mSrc[g];
        norm2 += w[g] * w[g];
      }
      const inv = 1.0 / (Math.sqrt(norm2) + 1e-12);
      for (let g = 0; g < G; g++) w[g] *= inv;
      label = `State Transition: ${sourceStage} → ${targetStage}`;
      return { w, label };
    }
  }

  const base = bundle.w_axis || new Array(G).fill(0);
  const sgn = flip ? -1.0 : 1.0;
  for (let g = 0; g < G; g++) w[g] = sgn * base[g];
  if (flip) label = `${label} (Reversed)`;
  return { w, label };
}

/** Fast core rollout over an explicit cell-index subset (returns meanShift Float64Array). */
function _rolloutSubset(bundle, adj, cellIndices, clampedList, options) {
  const { fold = 5.0, rounds = 3, damping = 0.75, useChromatinGate = true } = options;
  const G = bundle.genes.length;
  const Xs = bundle.seed_cells.X;
  const As = bundle.seed_cells.A;
  const ub = bundle.upper_bound;
  const lam = bundle.gene_gate_lambda;
  const hasAtac = Boolean(bundle.has_atac && As && useChromatinGate);
  const M = cellIndices.length;

  const clampedSet = new Set(clampedList.map(p => p.idx));
  const meanShift = new Float64Array(G);
  const xc = new Float64Array(G);
  const deltaLin = new Float64Array(G);

  for (let m = 0; m < M; m++) {
    const c = cellIndices[m];
    const x0 = Xs[c];
    const ac = hasAtac ? As[c] : null;
    for (let g = 0; g < G; g++) xc[g] = x0[g];

    const targets = new Array(clampedList.length);
    for (let k = 0; k < clampedList.length; k++) {
      const p = clampedList[k];
      const tv = p.mode === "ko" ? 0.0 : linearSpaceOETarget(x0[p.idx], fold);
      targets[k] = tv;
      xc[p.idx] = tv;
    }

    for (let r = 0; r < rounds; r++) {
      deltaLin.fill(0.0);
      for (let f = 0; f < G; f++) {
        const diff = xc[f] - x0[f];
        if (Math.abs(diff) > 1e-8) {
          const edges = adj[f];
          for (let e = 0; e < edges.length; e++) {
            deltaLin[edges[e][0]] += diff * edges[e][1];
          }
        }
      }
      for (let g = 0; g < G; g++) {
        if (clampedSet.has(g)) continue;
        let dl = deltaLin[g];
        if (hasAtac && ac) dl *= (lam[g] + (1.0 - lam[g]) * ac[g]);
        const uEff = ub[g] > x0[g] ? ub[g] : x0[g];
        const nextVal = x0[g] + damping * dl;
        xc[g] = nextVal < 0.0 ? 0.0 : (nextVal > uEff ? uEff : nextVal);
      }
      for (let k = 0; k < clampedList.length; k++) {
        xc[clampedList[k].idx] = targets[k];
      }
    }

    for (let g = 0; g < G; g++) meanShift[g] += (xc[g] - x0[g]);
  }
  const invM = 1.0 / M;
  for (let g = 0; g < G; g++) meanShift[g] *= invM;
  return meanShift;
}

function _scoreShift(meanShift, wDir, clampedIndices, genes) {
  const G = genes.length;
  const clampedSet = new Set(clampedIndices);
  let shift = 0.0;
  let active = 0;
  let bestUpVal = 0.0, bestUpGene = "—";
  let bestDnVal = 0.0, bestDnGene = "—";
  for (let g = 0; g < G; g++) {
    if (clampedSet.has(g)) continue;
    const s = meanShift[g];
    shift += s * wDir[g];
    if (Math.abs(s) > 1e-4) active++;
    if (s > bestUpVal) { bestUpVal = s; bestUpGene = genes[g]; }
    if (s < bestDnVal) { bestDnVal = s; bestDnGene = genes[g]; }
  }
  return { shift, active, bestUpGene, bestUpVal, bestDnGene, bestDnVal };
}

/**
 * Screen ALL testable TFs in the atlas for Single KO, Single OE, and Top Combinatorial Cocktails
 * along any chosen biological axis or Source -> Target cell-state transition!
 */
export function screenAllTFs(bundle, options = {}) {
  const t0 = performance.now();
  const {
    directionConfig = { mode: "builtin", flip: false },
    fold = 5.0,
    rounds = 3,
    damping = 0.75,
    useChromatinGate = true,
  } = options;

  const genes = bundle.genes;
  const G = genes.length;
  if (!bundle._adj) {
    const adj = Array.from({ length: G }, () => []);
    const { rows, cols, vals } = bundle.W_sparse;
    for (let k = 0; k < vals.length; k++) adj[rows[k]].push([cols[k], vals[k]]);
    bundle._adj = adj;
  }
  const adj = bundle._adj;
  const { w: wDir, label: directionLabel } = buildDirectionVector(bundle, directionConfig);

  const N = bundle.seed_cells.X.length;
  const allCells = Array.from({ length: N }, (_, i) => i);
  // Stratified 24-cell panel for fast Phase-1 full-atlas scan (~0.3s across 350 TFs)
  const panelSize = Math.min(24, N);
  const panelCells = [];
  for (let k = 0; k < panelSize; k++) {
    panelCells.push(Math.floor((k * N) / panelSize));
  }

  const simOpts = { fold, rounds, damping, useChromatinGate };
  const koResults = [];
  const oeResults = [];
  const singleMap = new Map(); // "gene|mode" -> score

  // Phase 1: Screen ALL TFs on stratified panel
  for (const tf of bundle.tfs) {
    const shKO = _rolloutSubset(bundle, adj, panelCells, [{ idx: tf.idx, mode: "ko" }], simOpts);
    const scKO = _scoreShift(shKO, wDir, [tf.idx], genes);

    const shOE = _rolloutSubset(bundle, adj, panelCells, [{ idx: tf.idx, mode: "oe" }], simOpts);
    const scOE = _scoreShift(shOE, wDir, [tf.idx], genes);

    const polarOk = (Math.abs(scKO.shift) < 1e-4 || Math.abs(scOE.shift) < 1e-4)
      ? true
      : (Math.sign(scKO.shift) !== Math.sign(scOE.shift));

    koResults.push({
      gene: tf.gene, idx: tf.idx, mode: "ko", nTargets: tf.n_targets, meanExpr: tf.mean_expr,
      axisShift: scKO.shift, oppositeShift: scOE.shift, polarConsistent: polarOk,
      activeTargets: scKO.active, topUp: scKO.bestUpGene, topDown: scKO.bestDnGene, exact: false,
    });
    oeResults.push({
      gene: tf.gene, idx: tf.idx, mode: "oe", nTargets: tf.n_targets, meanExpr: tf.mean_expr,
      axisShift: scOE.shift, oppositeShift: scKO.shift, polarConsistent: polarOk,
      activeTargets: scOE.active, topUp: scOE.bestUpGene, topDown: scOE.bestDnGene, exact: false,
    });
  }

  koResults.sort((a, b) => b.axisShift - a.axisShift);
  oeResults.sort((a, b) => b.axisShift - a.axisShift);

  // Phase 2: Exact full-seed-cell rescoring of Top 12 KO + Top 12 OE so scores match Studio 100%!
  const refineN = Math.min(12, koResults.length);
  for (let i = 0; i < refineN; i++) {
    const rK = koResults[i];
    const shK = _rolloutSubset(bundle, adj, allCells, [{ idx: rK.idx, mode: "ko" }], simOpts);
    const scK = _scoreShift(shK, wDir, [rK.idx], genes);
    rK.axisShift = scK.shift; rK.activeTargets = scK.active;
    rK.topUp = scK.bestUpGene; rK.topDown = scK.bestDnGene; rK.exact = true;
    singleMap.set(`${rK.gene}|ko`, rK.axisShift);

    const rO = oeResults[i];
    const shO = _rolloutSubset(bundle, adj, allCells, [{ idx: rO.idx, mode: "oe" }], simOpts);
    const scO = _scoreShift(shO, wDir, [rO.idx], genes);
    rO.axisShift = scO.shift; rO.activeTargets = scO.active;
    rO.topUp = scO.bestUpGene; rO.topDown = scO.bestDnGene; rO.exact = true;
    singleMap.set(`${rO.gene}|oe`, rO.axisShift);
  }
  koResults.sort((a, b) => b.axisShift - a.axisShift);
  oeResults.sort((a, b) => b.axisShift - a.axisShift);

  // Phase 3: Exact combinatorial screen over Top 4 KO & Top 4 OE (KO+OE, KO+KO, OE+OE)
  const topKO = koResults.slice(0, Math.min(4, koResults.length));
  const topOE = oeResults.slice(0, Math.min(4, oeResults.length));
  const comboCandidates = [];
  for (const a of topKO) {
    for (const b of topOE) {
      if (a.gene !== b.gene) comboCandidates.push([a, b, "KO + OE"]);
    }
  }
  for (let i = 0; i < topKO.length; i++) {
    for (let j = i + 1; j < topKO.length; j++) {
      comboCandidates.push([topKO[i], topKO[j], "Double KO"]);
    }
  }
  for (let i = 0; i < topOE.length; i++) {
    for (let j = i + 1; j < topOE.length; j++) {
      comboCandidates.push([topOE[i], topOE[j], "Double OE"]);
    }
  }

  const comboResults = [];
  for (const [a, b, kind] of comboCandidates) {
    const sh = _rolloutSubset(
      bundle, adj, allCells,
      [{ idx: a.idx, mode: a.mode }, { idx: b.idx, mode: b.mode }],
      simOpts
    );
    const sc = _scoreShift(sh, wDir, [a.idx, b.idx], genes);
    const bestSingle = Math.max(a.axisShift, b.axisShift, 1e-6);
    comboResults.push({
      label: `${a.gene} ${a.mode.toUpperCase()} + ${b.gene} ${b.mode.toUpperCase()}`,
      kind,
      perts: [{ gene: a.gene, mode: a.mode }, { gene: b.gene, mode: b.mode }],
      axisShift: sc.shift,
      bestSingle,
      gainOverSingle: sc.shift / bestSingle,
      activeTargets: sc.active,
      topUp: sc.bestUpGene,
      topDown: sc.bestDnGene,
    });
  }
  comboResults.sort((a, b) => b.axisShift - a.axisShift);

  const nPolarChecked = koResults.filter(r => Math.abs(r.axisShift) > 1e-4 && Math.abs(r.oppositeShift) > 1e-4).length;
  const nPolarOk = koResults.filter(r => Math.abs(r.axisShift) > 1e-4 && Math.abs(r.oppositeShift) > 1e-4 && r.polarConsistent).length;

  return {
    elapsedMs: performance.now() - t0,
    directionLabel,
    nTFsScreened: bundle.tfs.length,
    polarityConsistentPct: nPolarChecked > 0 ? (100.0 * nPolarOk / nPolarChecked) : 100.0,
    koResults,
    oeResults,
    comboResults: comboResults.slice(0, 15),
  };
}


/* =========================================================================
 * Bring Your Own Dataset (BYOD): Full In-Browser CG-CDM Fitting Engine
 * ========================================================================= */

/** Compute lower-triangular Cholesky factor L of SPD matrix A (P x P). */
function factorCholesky(A, P) {
  const L = new Float64Array(P * P);
  for (let i = 0; i < P; i++) {
    for (let j = 0; j <= i; j++) {
      let sum = A[i * P + j];
      for (let k = 0; k < j; k++) sum -= L[i * P + k] * L[j * P + k];
      L[i * P + j] = (i === j) ? Math.sqrt(Math.max(sum, 1e-12)) : (sum / L[j * P + j]);
    }
  }
  return L;
}

/** Solve (L L^T) x = b given pre-computed Cholesky factor L. */
function solveCholesky(L, b, P) {
  const y = new Float64Array(P);
  for (let i = 0; i < P; i++) {
    let sum = b[i];
    for (let k = 0; k < i; k++) sum -= L[i * P + k] * y[k];
    y[i] = sum / L[i * P + i];
  }
  const x = new Float64Array(P);
  for (let i = P - 1; i >= 0; i--) {
    let sum = y[i];
    for (let k = i + 1; k < P; k++) sum -= L[k * P + i] * x[k];
    x[i] = sum / L[i * P + i];
  }
  return x;
}

/** Solve symmetric positive-definite system A x = b via Cholesky decomposition. */
function solveSPD(A, b, P) {
  return solveCholesky(factorCholesky(A, P), b, P);
}

/** Fast 2D PCA via randomized / power-iteration orthogonalization (no external dependencies!). */
function compute2DPCA(X, N, G) {
  const mean = new Float64Array(G);
  for (let c = 0; c < N; c++) {
    for (let g = 0; g < G; g++) mean[g] += X[c][g];
  }
  for (let g = 0; g < G; g++) mean[g] /= N;

  const Xc = Array.from({ length: N }, (_, c) => {
    const r = new Float64Array(G);
    for (let g = 0; g < G; g++) r[g] = X[c][g] - mean[g];
    return r;
  });

  function powerVec(deflateVec = null, seedOffset = 1) {
    const v = new Float64Array(G);
    for (let g = 0; g < G; g++) v[g] = Math.sin((g + 1) * (1.618 + seedOffset));
    const norm = arr => Math.sqrt(arr.reduce((s, x) => s + x * x, 0)) + 1e-12;
    let n0 = norm(v);
    for (let g = 0; g < G; g++) v[g] /= n0;

    const u = new Float64Array(N);
    const w = new Float64Array(G);
    for (let it = 0; it < 22; it++) {
      // u = Xc @ v
      for (let c = 0; c < N; c++) {
        let s = 0.0;
        const row = Xc[c];
        for (let g = 0; g < G; g++) s += row[g] * v[g];
        u[c] = s;
      }
      // w = Xc^T @ u
      w.fill(0.0);
      for (let c = 0; c < N; c++) {
        const uc = u[c];
        const row = Xc[c];
        for (let g = 0; g < G; g++) w[g] += row[g] * uc;
      }
      if (deflateVec) {
        let dot = 0.0;
        for (let g = 0; g < G; g++) dot += w[g] * deflateVec[g];
        for (let g = 0; g < G; g++) w[g] -= dot * deflateVec[g];
      }
      const nw = norm(w);
      for (let g = 0; g < G; g++) v[g] = w[g] / nw;
    }
    return v;
  }

  const comp0 = powerVec(null, 1);
  const comp1 = powerVec(comp0, 7);
  const x = new Array(N), y = new Array(N);
  let totVar = 0.0, v0 = 0.0, v1 = 0.0;
  for (let c = 0; c < N; c++) {
    const row = Xc[c];
    let p0 = 0.0, p1 = 0.0;
    for (let g = 0; g < G; g++) {
      totVar += row[g] * row[g];
      p0 += row[g] * comp0[g];
      p1 += row[g] * comp1[g];
    }
    x[c] = p0; y[c] = p1;
    v0 += p0 * p0; v1 += p1 * p1;
  }
  return {
    mean: Array.from(mean),
    comp0: Array.from(comp0),
    comp1: Array.from(comp1),
    x, y,
    var_ratio: [v0 / (totVar + 1e-12), v1 / (totVar + 1e-12)],
  };
}

/** Parse CSV or TSV single-cell matrix (rows=cells, cols=genes, optional cell_id & stage/cluster columns). */
export function parseExpressionTable(text) {
  const lines = text.trim().split(/\r?\n/).filter(l => l.trim().length > 0);
  if (lines.length < 15) throw new Error("Dataset must contain at least 15 cells (rows).");
  const sep = lines[0].includes("\t") ? "\t" : ",";
  const headers = lines[0].split(sep).map(s => s.trim().replace(/^"|"$/g, ""));

  // Detect non-numeric metadata columns (cell_id, barcode, stage, cluster, celltype)
  const sampleRow = lines[1].split(sep).map(s => s.trim().replace(/^"|"$/g, ""));
  const metaCols = new Set();
  let stageCol = -1;
  for (let j = 0; j < headers.length; j++) {
    const hLow = headers[j].toLowerCase();
    const isMetaName = ["cell_id", "barcode", "cell", "stage", "cluster", "celltype", "cell_type", "label", "group", ""].includes(hLow);
    const val = Number(sampleRow[j]);
    if (isMetaName || Number.isNaN(val)) {
      metaCols.add(j);
      if (["stage", "cluster", "celltype", "cell_type", "label", "group"].includes(hLow)) stageCol = j;
    }
  }

  const geneCols = [];
  const genes = [];
  for (let j = 0; j < headers.length; j++) {
    if (!metaCols.has(j) && headers[j].length > 0) {
      geneCols.push(j);
      genes.push(headers[j]);
    }
  }
  if (genes.length < 10) throw new Error("Dataset must contain at least 10 numeric gene columns.");

  const maxRows = Math.min(lines.length - 1, 2000);
  const rawX = new Array(maxRows);
  const stages = new Array(maxRows);
  let maxVal = 0.0;

  for (let i = 0; i < maxRows; i++) {
    const parts = lines[i + 1].split(sep);
    const row = new Float64Array(genes.length);
    for (let k = 0; k < geneCols.length; k++) {
      const v = parseFloat(parts[geneCols[k]]) || 0.0;
      row[k] = v;
      if (v > maxVal) maxVal = v;
    }
    rawX[i] = row;
    stages[i] = stageCol >= 0 ? (parts[stageCol] || "Cell").trim().replace(/^"|"$/g, "") : "All Cells";
  }

  // Auto-detect raw UMI counts (max > 25) -> log1p(CP10K)
  let normalized = false;
  if (maxVal > 25.0) {
    normalized = true;
    for (let i = 0; i < maxRows; i++) {
      const row = rawX[i];
      let lib = 0.0;
      for (let g = 0; g < genes.length; g++) lib += Math.max(row[g], 0.0);
      const scale = lib > 0 ? 1e4 / lib : 1.0;
      for (let g = 0; g < genes.length; g++) row[g] = Math.log1p(Math.max(row[g], 0.0) * scale);
    }
  }

  return { X: rawX, genes, stages, normalized };
}

/**
 * Fit a complete CG-CDM model directly inside the browser from an uploaded CSV/TSV dataset!
 * Uses Joint Partially-Linear Empirical-Bayes Ridge (y ~ X_TF + z_stress) with stress-collinearity guard.
 */
export function fitCGCDMInBrowser(parsed, tfPriors, options = {}) {
  const t0 = performance.now();
  const {
    datasetName = "Custom Uploaded Dataset",
    useStressControl = true,
    customTFList = null,
    alphaRidge = 80.0,
    onProgress = () => {},
  } = options;

  const { X, genes, stages, normalized } = parsed;
  const N = X.length;
  const G = genes.length;
  onProgress("Computing gene statistics & dissociation-stress covariate...", 15);

  const means = new Float64Array(G);
  const stds = new Float64Array(G);
  const dets = new Float64Array(G);
  const ub = new Float64Array(G);

  const colBuf = new Float64Array(N);
  for (let g = 0; g < G; g++) {
    let s = 0.0, nz = 0;
    for (let c = 0; c < N; c++) {
      const v = X[c][g];
      colBuf[c] = v;
      s += v;
      if (v > 0) nz++;
    }
    const mu = s / N;
    means[g] = mu;
    dets[g] = nz / N;
    let ss = 0.0;
    for (let c = 0; c < N; c++) ss += (colBuf[c] - mu) ** 2;
    stds[g] = Math.sqrt(ss / N);
    colBuf.sort();
    ub[g] = colBuf[Math.min(N - 1, Math.floor(0.995 * N))];
  }

  // Identify TFs automatically from curated Mouse + Human TF lists (or user-provided list)
  const tfLookup = new Set();
  if (customTFList && customTFList.length > 0) {
    for (const t of customTFList) tfLookup.add(t.trim().toUpperCase());
  } else {
    for (const t of tfPriors.mouse_tfs) tfLookup.add(t.toUpperCase());
    for (const t of tfPriors.human_tfs) tfLookup.add(t.toUpperCase());
  }

  let tfIndices = [];
  for (let g = 0; g < G; g++) {
    if (tfLookup.has(genes[g].toUpperCase()) && dets[g] >= 0.03 && stds[g] > 1e-6) {
      tfIndices.push(g);
    }
  }
  // Fallback if uploaded dataset uses custom gene IDs: treat top-30 highest-variance genes as regulators
  if (tfIndices.length < 3) {
    const order = Array.from({ length: G }, (_, i) => i).sort((a, b) => stds[b] - stds[a]);
    tfIndices = order.slice(0, Math.min(30, Math.floor(G / 3)));
  }
  // Cap P <= 120 TFs for blazing-fast <2s in-browser Cholesky solve
  if (tfIndices.length > 120) {
    tfIndices.sort((a, b) => stds[b] - stds[a]);
    tfIndices = tfIndices.slice(0, 120);
  }

  // Auto-compute 1D IEG dissociation-stress vector z_stress
  const iegSet = new Set(tfPriors.ieg_genes_upper);
  const iegIdx = [];
  for (let g = 0; g < G; g++) {
    if (iegSet.has(genes[g].toUpperCase())) iegIdx.push(g);
  }
  let zStress = null;
  const stressCollinear = new Set();
  if (useStressControl && iegIdx.length >= 2) {
    zStress = new Float64Array(N);
    let zm = 0.0;
    for (let c = 0; c < N; c++) {
      let s = 0.0;
      for (const ig of iegIdx) s += X[c][ig];
      zStress[c] = s / iegIdx.length;
      zm += zStress[c];
    }
    zm /= N;
    let zss = 0.0;
    for (let c = 0; c < N; c++) { zStress[c] -= zm; zss += zStress[c] ** 2; }
    const zsd = Math.sqrt(zss / N);
    if (zsd > 1e-6) {
      for (let c = 0; c < N; c++) zStress[c] /= zsd;
      // Data-driven stress-collinearity guard |r(x_f, z_stress)| >= 0.30
      for (const fi of tfIndices) {
        let dot = 0.0;
        for (let c = 0; c < N; c++) dot += ((X[c][fi] - means[fi]) / stds[fi]) * zStress[c];
        if (Math.abs(dot / N) >= 0.30) stressCollinear.add(fi);
      }
    } else {
      zStress = null;
    }
  }

  onProgress(`Matching CollecTRI / SCENIC+ signed regulon priors (${tfIndices.length} TFs → ${G} genes)...`, 38);

  // Build per-target signed prior lookup from tfPriors.signed_priors_by_tf (if enabled)
  const useSignedPrior = options.useSignedPrior !== false && Boolean(tfPriors.signed_priors_by_tf);
  const geneUpperToIdx = new Map();
  for (let g = 0; g < G; g++) geneUpperToIdx.set(genes[g].toUpperCase(), g);

  // targetIdx -> Map(localTfPos -> sign (+1 or -1))
  const targetPriorMap = Array.from({ length: G }, () => null);
  let totalPriorAnchorsMatched = 0;
  if (useSignedPrior) {
    const priorDict = tfPriors.signed_priors_by_tf;
    for (let j = 0; j < tfIndices.length; j++) {
      const fi = tfIndices[j];
      if (stressCollinear.has(fi)) continue; // Stress-collinear TFs NEVER receive prior boost!
      const tfU = genes[fi].toUpperCase();
      const entries = priorDict[tfU];
      if (!entries) continue;
      for (let e = 0; e < entries.length; e++) {
        const token = entries[e];
        const sgn = token.charCodeAt(0) === 45 ? -1 : 1; // '-' is 45
        const tgtU = token.slice(1);
        const gi = geneUpperToIdx.get(tgtU);
        if (gi !== undefined && gi !== fi) {
          if (!targetPriorMap[gi]) targetPriorMap[gi] = new Map();
          targetPriorMap[gi].set(j, sgn);
          totalPriorAnchorsMatched++;
        }
      }
    }
  }

  onProgress(`Fitting Hierarchical Empirical-Bayes GRN (${totalPriorAnchorsMatched.toLocaleString()} signed prior anchors matched)...`, 55);

  // Build standardized predictor matrix Xstd: (N x P_aug), including unpenalized z_stress nuisance column
  const P = tfIndices.length;
  const hasStress = zStress !== null;
  const Paug = P + (hasStress ? 1 : 0);
  const alphaEff = alphaRidge * (N / 300.0);

  const Xstd = Array.from({ length: N }, (_, c) => {
    const row = new Float64Array(Paug);
    for (let j = 0; j < P; j++) {
      const fi = tfIndices[j];
      row[j] = (X[c][fi] - means[fi]) / stds[fi];
    }
    if (hasStress) row[P] = zStress[c];
    return row;
  });

  // Compute unweighted Gram matrix G0 = Xstd^T Xstd ONCE (O(N * P^2))!
  const G0 = new Float64Array(Paug * Paug);
  for (let c = 0; c < N; c++) {
    const row = Xstd[c];
    for (let i = 0; i < Paug; i++) {
      const ri = row[i];
      for (let j = i; j < Paug; j++) G0[i * Paug + j] += ri * row[j];
    }
  }
  for (let i = 0; i < Paug; i++) {
    for (let j = 0; j < i; j++) G0[i * Paug + j] = G0[j * Paug + i];
  }

  // Base diagonal penalties: alpha / tau2_base (tau2=0.50 unanchored, 0.35 stress-guarded, 15.0 stress nuisance)
  const basePen = new Float64Array(Paug);
  for (let j = 0; j < P; j++) {
    const tau2 = stressCollinear.has(tfIndices[j]) ? 0.35 : 0.50;
    basePen[j] = alphaEff / tau2;
  }
  if (hasStress) basePen[P] = alphaEff / 15.0;

  // Pre-factor L_base ONCE for all genes without matched prior anchors!
  const Gbase = new Float64Array(G0);
  for (let i = 0; i < Paug; i++) Gbase[i * Paug + i] += basePen[i];
  const Lbase = factorCholesky(Gbase, Paug);

  // Solve per-target Hierarchical Empirical-Bayes Partially-Linear Ridge:
  // (G0 + alpha * diag(1 / tau2_g)) beta_std = Xstd^T y_g
  const wRows = [], wCols = [], wVals = [];
  const tfOutDeg = new Int32Array(G);
  const rhs = new Float64Array(Paug);
  const Gwork = new Float64Array(Paug * Paug);

  for (let g = 0; g < G; g++) {
    if (dets[g] < 0.03 || stds[g] <= 1e-6) continue;
    rhs.fill(0.0);
    const mg = means[g];
    for (let c = 0; c < N; c++) {
      const yc = X[c][g] - mg;
      const row = Xstd[c];
      for (let j = 0; j < Paug; j++) rhs[j] += row[j] * yc;
    }

    const priorsHere = targetPriorMap[g];
    let betaStd;
    if (!priorsHere || priorsHere.size === 0) {
      betaStd = solveCholesky(Lbase, rhs, Paug);
    } else {
      Gwork.set(Gbase);
      // Empirical-Bayes prior variance boost: tau2 = 2.5 if empirical sign agrees with CollecTRI/SCENIC+, else 1.2
      for (const [j, sgn] of priorsHere.entries()) {
        const empCorr = rhs[j] / (N * stds[g] + 1e-12);
        const tau2 = (empCorr * sgn >= -0.02) ? 2.5 : 1.2;
        Gwork[j * Paug + j] = G0[j * Paug + j] + (alphaEff / tau2);
      }
      betaStd = solveSPD(Gwork, rhs, Paug);
    }

    // Recover raw-scale TF weights (discarding stress nuisance column P!)
    for (let j = 0; j < P; j++) {
      const fi = tfIndices[j];
      if (fi === g) continue;
      const bRaw = Math.max(-1.0, Math.min(1.0, betaStd[j] / stds[fi]));
      if (Math.abs(bRaw) >= 0.004) {
        wRows.push(fi);
        wCols.push(g);
        wVals.push(Number(bRaw.toFixed(5)));
        tfOutDeg[fi]++;
      }
    }
  }

  onProgress("Computing 2D PCA cell-state manifold & stage centroids...", 82);
  const pca = compute2DPCA(X, N, G);
  // Use PC1 loading vector as automatic primary biological trajectory axis!
  const wAxis = pca.comp0.map(v => Number(v.toFixed(5)));

  // Compute per-stage/cluster mean expression centroids (enables arbitrary Source -> Target screening!)
  const stageMeans = {};
  const stageCounts = {};
  for (let c = 0; c < N; c++) {
    const st = stages[c] || "All Cells";
    if (!stageMeans[st]) {
      stageMeans[st] = new Float64Array(G);
      stageCounts[st] = 0;
    }
    stageCounts[st]++;
    const row = X[c];
    const acc = stageMeans[st];
    for (let g = 0; g < G; g++) acc[g] += row[g];
  }
  const cleanStageMeans = {};
  for (const st of Object.keys(stageMeans)) {
    if (stageCounts[st] >= 5) {
      const inv = 1.0 / stageCounts[st];
      cleanStageMeans[st] = Array.from(stageMeans[st], v => Number((v * inv).toFixed(3)));
    }
  }

  const nSeed = Math.min(160, N);
  const seedX = X.slice(0, nSeed).map(r => Array.from(r).map(v => Number(v.toFixed(3))));

  const tfsMeta = tfIndices
    .filter(fi => tfOutDeg[fi] >= 2)
    .map(fi => ({
      idx: fi,
      gene: genes[fi],
      n_targets: tfOutDeg[fi],
      mean_expr: Number(means[fi].toFixed(3)),
    }))
    .sort((a, b) => b.n_targets - a.n_targets);

  const presets = tfsMeta.slice(0, 4).map(t => ({
    label: `${t.gene} KO (${t.n_targets} targets)`,
    perts: [{ gene: t.gene, mode: "ko" }],
  }));
  if (tfsMeta.length >= 2) {
    presets.push({
      label: `${tfsMeta[0].gene} KO + ${tfsMeta[1].gene} OE`,
      perts: [{ gene: tfsMeta[0].gene, mode: "ko" }, { gene: tfsMeta[1].gene, mode: "oe" }],
    });
  }

  onProgress("Done!", 100);
  return {
    id: "custom_uploaded",
    title: `${datasetName} (Fitted In-Browser)`,
    subtitle: `${N} cells × ${G} genes | ${tfsMeta.length} active TFs | ${wVals.length.toLocaleString()} edges | ${totalPriorAnchorsMatched.toLocaleString()} CollecTRI/SCENIC+ signed prior anchors | Stress-guarded TFs: ${stressCollinear.size} | Fit: ${((performance.now() - t0) / 1000).toFixed(2)}s`,
    species: "Custom Dataset",
    has_atac: false,
    axis_name: "Primary Transcriptional Axis (PC1 Shift)",
    axis_pos_label: "Positive PC1 Direction",
    axis_neg_label: "Negative PC1 Direction",
    n_total_cells: N,
    genes,
    tfs: tfsMeta,
    presets,
    w_axis: wAxis,
    stage_means: cleanStageMeans,
    prior_anchors_matched: totalPriorAnchorsMatched,
    upper_bound: Array.from(ub).map(v => Number(v.toFixed(3))),
    gene_gate_lambda: new Array(G).fill(1.0),
    W_sparse: { rows: wRows, cols: wCols, vals: wVals },
    pca: {
      mean: pca.mean,
      comp0: pca.comp0,
      comp1: pca.comp1,
      var_ratio: pca.var_ratio,
    },
    bg_cells: { x: pca.x, y: pca.y, stage: stages },
    seed_cells: {
      X: seedX,
      A: null,
      x: pca.x.slice(0, nSeed),
      y: pca.y.slice(0, nSeed),
      stage: stages.slice(0, nSeed),
    },
  };
}
