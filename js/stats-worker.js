/* Statistics worker: Wilcoxon rank-sum (Mann-Whitney U) on every panel gene, exact hypergeometric composition tests,
   neighbourhood enrichment by label permutation, and co-expression inside a selection. All computed here, in the browser.
   Dataset-agnostic: the main thread names the bundle (init) or hands over in-memory arrays (init-mem). */
"use strict";
let META = null, N = 0, G = 0, EXPR = null, LAB = null, KNN = null, READY = false, SCALE = 20, LL = 4, LIX = { class: 0, subclass: 1, division: 2, structure: 3 };
let base = null;
async function bin(name) { const r = await fetch(base + name); if (!r.ok) throw new Error(name + " " + r.status); return r.arrayBuffer(); }
function setMeta(meta) {
  META = meta; N = META.n; G = META.genes.length; SCALE = META.expr_scale;
  if (META.levels && META.levels.length) { LL = META.levels.length; LIX = {}; META.levels.forEach((l, i) => LIX[l.key] = i); }
}
async function init(m) {
  base = new URL(m.base, self.location.href).href;
  setMeta(await (await fetch(base + m.manifest)).json());
  LAB = new Uint16Array(await bin("labels.u16")); KNN = new Uint32Array(await bin("knn.u32"));
  EXPR = new Uint8Array(N * G); let done = 0;
  await Promise.all(META.expr_chunks.map(async c => { const b = new Uint8Array(await bin(c.file)); EXPR.set(b, c.g0 * N); done++; postMessage({ type: "progress", done, total: META.expr_chunks.length }); }));
  READY = true; postMessage({ type: "ready", n: N, g: G });
}
function initMem(m) { /* in-memory dataset from the drag-drop path; buffers arrive transferred */
  setMeta(m.meta); EXPR = new Uint8Array(m.expr); LAB = new Uint16Array(m.labels); KNN = m.knn ? new Uint32Array(m.knn) : null;
  READY = true; postMessage({ type: "ready", n: N, g: G });
}
/* log10 of the two-sided normal tail, stable for large z */
function log10p2(z) { z = Math.abs(z); if (z < 6) { return Math.log10(Math.max(1e-300, erfc(z / Math.SQRT2))); }
  const x = z / Math.SQRT2; const ln = -x * x - Math.log(x * Math.sqrt(Math.PI)) + Math.log(1 - 1 / (2 * x * x) + 3 / (4 * x ** 4)); return ln / Math.LN10; }
function erfc(x) { const t = 1 / (1 + 0.5 * Math.abs(x)); const r = t * Math.exp(-x * x - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? r : 2 - r; }
function bh(logp) { /* Benjamini-Hochberg step-up on log10 p; returns log10 q */
  const m = logp.length, idx = [...logp.keys()].sort((a, b) => logp[a] - logp[b]); const q = new Float64Array(m); let cur = Infinity;
  for (let r = m - 1; r >= 0; r--) { const v = logp[idx[r]] + Math.log10(m / (r + 1)); if (v < cur) cur = v; q[idx[r]] = Math.min(0, cur); }
  return q; }
function wilcoxon(groupOf, gA, gB) {
  let n1 = 0, n2 = 0; for (let i = 0; i < N; i++) { const g = groupOf[i]; if (g === gA) n1++; else if (gB === -1 ? g !== gA : g === gB) n2++; }
  const out = []; const h1 = new Float64Array(256), h2 = new Float64Array(256); const Nn = n1 + n2;
  for (let g = 0; g < G; g++) { h1.fill(0); h2.fill(0); const off = g * N;
    for (let i = 0; i < N; i++) { const s = groupOf[i]; if (s === gA) h1[EXPR[off + i]]++; else if (gB === -1 || s === gB) h2[EXPR[off + i]]++; }
    let below2 = 0, U = 0, T = 0, s1 = 0, s2 = 0, e1 = 0, e2 = 0;
    for (let v = 0; v < 256; v++) { const a = h1[v], b = h2[v]; U += a * (below2 + 0.5 * b); below2 += b; const t = a + b; T += t * t * t - t; s1 += a * v; s2 += b * v; if (v > 0) { e1 += a; e2 += b; } }
    const mu = n1 * n2 / 2, sd = Math.sqrt(n1 * n2 / 12 * ((Nn + 1) - T / (Nn * (Nn - 1))));
    const z = sd > 0 ? (U - mu - Math.sign(U - mu) * 0.5) / sd : 0;
    out.push({ g, gene: META.genes[g], lfc: (s1 / n1 - s2 / n2) / SCALE, auc: U / (n1 * n2), z, lp: sd > 0 ? log10p2(z) : 0, pctA: e1 / n1, pctB: e2 / n2, meanA: s1 / n1 / SCALE, meanB: s2 / n2 / SCALE }); }
  const lq = bh(out.map(o => o.lp)); out.forEach((o, i) => o.lq = lq[i]);
  return { n1, n2, genes: out };
}
let LF = null; function lfact(k) { if (!LF || LF.length <= k) { const m = Math.max(k + 1, N + 2); LF = new Float64Array(m); for (let i = 1; i < m; i++) LF[i] = LF[i - 1] + Math.log(i); } return LF[k]; }
function hyperLog(k, K, n, Nt) { return lfact(K) - lfact(k) - lfact(K - k) + lfact(Nt - K) - lfact(n - k) - lfact(Nt - K - n + k) - (lfact(Nt) - lfact(n) - lfact(Nt - n)); }
function tail(k, K, n, Nt, up) { /* exact hypergeometric tail, summed in log space */
  const lo = Math.max(0, n - (Nt - K)), hi = Math.min(n, K); let m = -Infinity, terms = [];
  const a = up ? k : lo, b = up ? hi : k; for (let j = a; j <= b; j++) { const t = hyperLog(j, K, n, Nt); terms.push(t); if (t > m) m = t; if (terms.length > 50 && t < m - 40) break; }
  let s = 0; for (const t of terms) s += Math.exp(t - m); return Math.min(0, (m + Math.log(s)) / Math.LN10); }
function composition(groupOf, gA, gB, level) {
  const labs = META.labels[level], C = labs.length; const cA = new Float64Array(C), cB = new Float64Array(C); let nA = 0, nB = 0;
  for (let i = 0; i < N; i++) { const s = groupOf[i], l = LAB[i * LL + level_ix(level)]; if (l >= C) continue; if (s === gA) { cA[l]++; nA++; } else if (gB === -1 || s === gB) { cB[l]++; nB++; } }
  const Nt = nA + nB, rows = [];
  for (let c = 0; c < C; c++) { const K = cA[c] + cB[c]; if (K === 0) continue; const k = cA[c]; const exp = K * nA / Nt;
    const lp = Math.min(0, Math.log10(2) + Math.min(tail(k, K, nA, Nt, true), tail(k, K, nA, Nt, false)));
    rows.push({ c, name: labs[c].name, color: labs[c].color, k, kB: cB[c], shareA: k / nA, shareB: cB[c] / Math.max(1, nB), ratio: (k + 0.5) / (exp + 0.5), lp }); }
  const lq = bh(rows.map(r => r.lp)); rows.forEach((r, i) => r.lq = lq[i]); rows.sort((a, b) => b.k - a.k); return { nA, nB, rows };
}
function level_ix(l) { const v = LIX[l]; return v == null ? 0 : v; }
function nhood(mask, level, perms) { /* restrict the 10-NN graph to selected cells, permute labels among them */
  const li = level_ix(level), C = META.labels[level].length; const ids = []; for (let i = 0; i < N; i++) if (mask[i]) ids.push(i);
  const K = META.K, lab = new Uint16Array(N).fill(65535); for (const i of ids) lab[i] = LAB[i * LL + li];
  const edges = []; for (const i of ids) for (let j = 0; j < K; j++) { const t = KNN[i * K + j]; if (mask[t]) edges.push(i, t); }
  const count = L => { const M = new Float64Array(C * C); for (let e = 0; e < edges.length; e += 2) { const a = L[edges[e]], b = L[edges[e + 1]]; if (a < C && b < C) M[a * C + b]++; } return M; };
  const obs = count(lab); const s1 = new Float64Array(C * C), s2 = new Float64Array(C * C); const vals = ids.map(i => lab[i]); const L2 = lab.slice();
  let seed = 12345; const rnd = () => (seed = (seed * 1103515245 + 12345) >>> 0) / 4294967296;
  for (let p = 0; p < perms; p++) { for (let i = vals.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); const t = vals[i]; vals[i] = vals[j]; vals[j] = t; }
    ids.forEach((id, q) => L2[id] = vals[q]); const M = count(L2); for (let k = 0; k < M.length; k++) { s1[k] += M[k]; s2[k] += M[k] * M[k]; } }
  const z = new Float64Array(C * C); for (let k = 0; k < z.length; k++) { const mu = s1[k] / perms, v = s2[k] / perms - mu * mu; z[k] = v > 1e-9 ? (obs[k] - mu) / Math.sqrt(v) : 0; }
  const present = new Uint32Array(C); for (const i of ids) { const l = lab[i]; if (l < C) present[l]++; }
  return { z: Array.from(z), C, present: Array.from(present), edges: edges.length / 2, n: ids.length, perms };
}
function coexpr(mask, g) { const ids = []; for (let i = 0; i < N; i++) if (mask[i]) ids.push(i); const n = ids.length;
  const a = new Float64Array(n); let ma = 0; for (let q = 0; q < n; q++) { a[q] = EXPR[g * N + ids[q]]; ma += a[q]; } ma /= n; let va = 0; for (let q = 0; q < n; q++) { a[q] -= ma; va += a[q] * a[q]; }
  const r = new Float64Array(G); for (let h = 0; h < G; h++) { const off = h * N; let mb = 0; for (let q = 0; q < n; q++) mb += EXPR[off + ids[q]]; mb /= n; let cov = 0, vb = 0; for (let q = 0; q < n; q++) { const b = EXPR[off + ids[q]] - mb; cov += a[q] * b; vb += b * b; } r[h] = va > 0 && vb > 0 ? cov / Math.sqrt(va * vb) : 0; }
  return { n, r: Array.from(r) }; }
onmessage = async e => {
  const m = e.data; const t0 = performance.now();
  try {
    if (m.type === "init") { try { return await init(m); } catch (err) { return postMessage({ type: "error", error: "failed to load the data bundle: " + String(err && err.message || err) }); } }
    if (m.type === "init-mem") { try { return await initMem(m); } catch (err) { return postMessage({ type: "error", error: "failed to boot from memory: " + String(err && err.message || err) }); } }
    if (!READY) return postMessage({ type: "error", id: m.id, error: "expression still loading" });
    if (m.type === "gene") { const v = EXPR.slice(m.g * N, (m.g + 1) * N); return postMessage({ type: "gene", id: m.id, g: m.g, v }, [v.buffer]); }
    let res;
    if (m.type === "compare") { let n1 = 0, n2 = 0; for (let i = 0; i < N; i++) { if (m.groupOf[i] === m.gA) n1++; else if (m.gB === -1 ? m.groupOf[i] !== m.gA : m.groupOf[i] === m.gB) n2++; } if (n1 < 2 || n2 < 2) return postMessage({ type: "error", id: m.id, error: `too few cells to test (${n1} vs ${n2}; both sides need at least 2)` }); res = { de: wilcoxon(m.groupOf, m.gA, m.gB), comp: composition(m.groupOf, m.gA, m.gB, m.level || (META.levels ? META.levels[0].key : "class")) }; }
    if (m.type === "nhood") res = nhood(m.mask, m.level || (META.levels ? META.levels[0].key : "class"), m.perms || 100);
    if (m.type === "coexpr") res = coexpr(m.mask, m.g);
    postMessage({ type: m.type, id: m.id, res, ms: performance.now() - t0 });
  } catch (err) { postMessage({ type: "error", id: m.id, error: String(err && err.stack || err) }); }
};
