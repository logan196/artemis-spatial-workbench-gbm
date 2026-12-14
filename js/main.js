/* Artemis Spatial Workbench: app logic. Public data only (Allen Brain Cell Atlas MERFISH, CC BY 4.0). */
"use strict";
(function () {
const { vivid, PointView, GridIndex, pointInPoly, hex2rgb, liftColor, lutCategorical, lutRamp, lutTwoGene, rampAt } = window.SVW;
const CH = window.SVWCharts;
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const el = (t, c, h) => { const e = document.createElement(t); if (c) e.className = c; if (h != null) e.innerHTML = h; return e; };
const fmt = n => Math.round(n).toLocaleString("en-US");
const DATA = "data/";
let REG = null, DS = null, LL = 4, PL = "class", TLs = [], RLs = [];
let LEVELS = {}, LI = {};
const S = { mode: "section", paint: { kind: "cat", level: "class" }, hidden: {}, lasso: null, selA: null, selB: null, polyA: null, polyB: null, polyPane: null, gene: null, gene2: null, tool: "selection", workerReady: false };
let M = null, A = null, N = 0, XY, UM, LAB, KNN, FLAGS, GROUP, tissue, umap, atlasView, gridT, gridU, gridA, worker, CO_CELL, CO_SP, ATL = null, ATLF = null;
const geneCache = new Map(); let reqId = 0; const pending = new Map();
const Q = new URLSearchParams(location.search);

/* ---------- status, notebook ---------- */
function status(t, busy) { $("#stA").innerHTML = `<i class="dot ${busy ? "busy" : ""}"></i>${t}`; }
const NBLOG = []; /* chronological; notebook pane shows newest first */
function hl(src) { /* tiny Python tokenizer, VS Code dark+ palette; escapes everything */
  const esc = s => CH.esc(s);
  const re = /(#[^\n]*)|("(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*')|\b(\d+\.?\d*(?:e-?\d+)?)\b|\b(import|from|as|for|in|if|else|elif|return|def|lambda|not|and|or|with|True|False|None|while)\b|([A-Za-z_][\w.]*)(?=\()|\b(np|sc|sq|ss|ad|plt|pd|Path)\b/g;
  let out = "", last = 0, m;
  while ((m = re.exec(src))) {
    out += esc(src.slice(last, m.index));
    const cls = m[1] ? "tok-c" : m[2] ? "tok-s" : m[3] ? "tok-n" : m[4] ? "tok-k" : m[5] ? "tok-f" : "tok-b";
    out += `<span class="${cls}">${esc(m[0])}</span>`;
    last = m.index + m[0].length;
  }
  return out + esc(src.slice(last));
}
function note(tool, code, result, ms, full) {
  NBLOG.push({ tool, code: full || code, t: new Date() });
  const e = el("div", "nb-e"); const ts = NBLOG[NBLOG.length - 1].t.toTimeString().slice(0, 8);
  e.innerHTML = `<div class="nb-h"><span class="nb-t">${CH.esc(tool)}</span><span class="sp"></span><span class="mut mono">${ts}${ms != null ? " · " + ms.toFixed(0) + " ms" : ""}</span><button class="nb-copy" data-nbi="${NBLOG.length - 1}">copy</button></div><pre class="nb-c">${hl(code)}</pre><div class="nb-r">${result}</div>`;
  $("#nb").prepend(e); $("#nbCount").textContent = $("#nb").children.length;
}
function nbPy() {
  const cite = (M && M.citation && M.citation.text) || "";
  const head = `# Artemis Spatial Workbench — session notebook (${new Date().toISOString().slice(0, 10)})\n# Data: ${cite}\n# Reproduces the computations run live in the browser worker:\n# Wilcoxon rank-sum + BH, exact hypergeometric, label-permutation z, Pearson r.\nimport numpy as np\nimport scanpy as sc\n\n`;
  return head + NBLOG.map(e => `# ── ${e.tool} · ${e.t.toTimeString().slice(0, 8)}\n${e.code}\n`).join("\n");
}
function toast(t) { const d = $("#toast"); d.innerHTML = t; d.classList.add("on"); clearTimeout(toast._t); toast._t = setTimeout(() => d.classList.remove("on"), 4200); }

/* ---------- loading ---------- */
async function bin(path) { const r = await fetch(DATA + path); if (!r.ok) throw new Error(path + " " + r.status); return r.arrayBuffer(); }
function call(type, payload, transfer) { return new Promise((res, rej) => { const id = ++reqId; pending.set(id, { res, rej }); worker.postMessage(Object.assign({ type, id }, payload), transfer || []); }); }
function applyManifest(m) { /* derive every level table from the manifest; no hardcoded taxonomy */
  M = m; N = M.n;
  const lv = M.levels && M.levels.length ? M.levels : [{ key: "class", label: "Class", group: "types" }, { key: "subclass", label: "Subclass", group: "types" }, { key: "division", label: "CCF division", group: "regions" }, { key: "structure", label: "CCF structure", group: "regions" }];
  M.levels = lv; LL = lv.length; LEVELS = {}; LI = {}; lv.forEach((l, i) => { LEVELS[l.key] = l.label; LI[l.key] = i; });
  TLs = lv.filter(l => l.group !== "regions"); RLs = lv.filter(l => l.group === "regions"); PL = (TLs[0] || lv[0]).key; if (!lv.some(l => l.key === S.paint.level)) S.paint = { kind: "cat", level: PL };
  M.noun = String(M.noun || "section").replace(/[<>"'&]/g, "").slice(0, 24) || "section";
  if (window.SVWCharts && SVWCharts.context) SVWCharts.context.source = (M.citation && M.citation.text) || M.source || "";
}
async function loadSection() {
  status(`Loading ${CH.esc(DS.name)}`, true);
  applyManifest(await (await fetch(DATA + DS.dir + "/" + DS.manifest)).json());
  const want = ["xy.f32", "umap.f32", "labels.u16", "knn.u32", "coexpr_cell.i8", "coexpr_spatial.i8"];
  const [xy, um, lab, knn, cc, cs] = await Promise.all(want.map(f => bin(DS.dir + "/" + f).catch(e => { if (f.startsWith("coexpr")) return null; throw e; })));
  bootData({ xy: new Float32Array(xy), um: new Float32Array(um), lab: new Uint16Array(lab), knn: new Uint32Array(knn), cc: cc ? new Int8Array(cc) : null, cs: cs ? new Int8Array(cs) : null },
    { type: "init", base: new URL(DATA + DS.dir + "/", location.href).href, manifest: DS.manifest });
}
function resetApp() { /* tear down views + worker so a dropped dataset can boot cleanly */
  if (worker) { worker.terminate(); worker = null; } pending.forEach(p => p.rej(new Error("dataset changed"))); pending.clear();
  if (window.SVWAsk && SVWAsk.reset) SVWAsk.reset();
  S.workerReady = false; S.selA = S.selB = S.hi = S.polyA = S.polyB = null; S.polyPane = S.polyPaneB = null; S.lastA = S.lastAB = null; S.hidden = {}; S.atlasFit = 0;
  ATL = null; ATLF = null; atlasView = null; if (toolCoexpr._c) toolCoexpr._c.clear(); geneCache.clear();
  for (const id of ["cvT", "ovT", "cvU", "ovU"]) { const c = document.getElementById(id); const n = c.cloneNode(false); c.replaceWith(n); }
  tissue = umap = null; $("#wk").classList.remove("ok"); $("#wkProg").style.width = "0";
  if (document.body.dataset.mode !== "section") { document.body.dataset.mode = "section"; S.mode = "section"; }
}
function bootData(d, workerInit, transfer) {
  if (tissue) resetApp();
  XY = d.xy; UM = d.um || null; LAB = d.lab; KNN = d.knn || null; CO_CELL = d.cc || null; CO_SP = d.cs || null;
  for (const lv of Object.keys(M.labels)) M.labels[lv].forEach(l => l.rgb = l.rgb || vivid(l.color));
  FLAGS = new Uint8Array(N); GROUP = new Uint8Array(N);
  if (KNN) { /* median distance to the nearest neighbour, computed from the shipped kNN graph, never hand-typed */
    const K = M.K, step = Math.max(1, Math.floor(N / 4000)), d2 = [];
    for (let i = 0; i < N; i += step) { const j = KNN[i * K]; d2.push(Math.hypot(XY[2 * i] - XY[2 * j], XY[2 * i + 1] - XY[2 * j + 1])); }
    d2.sort((a, b) => a - b); M.nn_med_um = d2[Math.floor(d2.length / 2)] * (M.units === "um" ? 1 : 1000);
  } else M.nn_med_um = 0;
  document.body.classList.toggle("noumap", !UM);
  tissue = new PointView($("#cvT"), { ysign: -1, size: 0.0115 });
  tissue.addLayer("d", { n: N, pos: XY, pscale: [1, 1], poff: [0, 0] }); tissue.use("d");
  M.tb = bounds(XY);
  if (UM) {
    umap = new PointView($("#cvU"), { ysign: 1, size: 0.05, dim: 0.25 });
    let ux0 = Infinity, ux1 = -Infinity, uy0 = Infinity, uy1 = -Infinity; for (let i = 0; i < N; i++) { const x = UM[2 * i], y = UM[2 * i + 1]; if (x < ux0) ux0 = x; if (x > ux1) ux1 = x; if (y < uy0) uy0 = y; if (y > uy1) uy1 = y; }
    M.ub = [ux0, ux1, uy0, uy1];
    umap.addLayer("d", { n: N, pos: UM, pscale: [1, 1], poff: [0, 0], size: (ux1 - ux0) / 520 }); umap.use("d");
    gridU = new GridIndex(i => UM[2 * i], i => UM[2 * i + 1], N, (ux1 - ux0) / 200);
    umap.fit(M.ub, 0.06, false); hookPane(umap, $("#ovU"), "umap"); umap.onframe = () => drawOverlay("umap");
  } else { umap = null; gridU = null; }
  gridT = new GridIndex(i => XY[2 * i], i => XY[2 * i + 1], N, 0.05);
  tissue.fit(M.tb, 0.04, false);
  hookPane(tissue, $("#ovT"), "tissue");
  tissue.onsettle = () => lens(); tissue.onframe = () => drawOverlay("tissue");
  setupHE();
  buildGeneSearch(); applyPaint(false); legend();
  worker = new Worker("js/stats-worker.js");
  worker.onmessage = e => { const m = e.data; if (m.type === "progress") { $("#wkProg").style.width = (100 * m.done / m.total) + "%"; status(`Streaming the ${M.genes.length}-gene matrix into the stats engine: ${m.done} of ${m.total} blocks`, true); return; }
    if (m.type === "ready") { S.workerReady = true; $("#wk").classList.add("ok"); $("#wkT").textContent = `stats engine ready · ${fmt(m.n)} cells x ${m.g} genes`; status("Ready. Draw a lasso (L) to get instant statistics."); note("load", `import scanpy as sc\nad = sc.read_h5ad("${M.section || DS.slug}.h5ad")  # ${fmt(m.n)} cells × ${m.g} genes`, `${fmt(m.n)} cells, ${m.g} genes in the browser worker`); if (window.SVWAsk) SVWAsk.ready(); return; }
    const p = pending.get(m.id); if (!p) { if (m.type === "error") { status("Stats engine failed: " + String(m.error).slice(0, 120), false); toast(`The stats engine hit an error: ${CH.esc(String(m.error).slice(0, 200))}`); } return; } pending.delete(m.id); if (m.type === "error") p.rej(new Error(m.error)); else p.res(m); };
  worker.onerror = e => { status("Stats engine crashed", false); toast(`The stats engine crashed: ${CH.esc(String(e.message || "unknown error"))}`); };
  worker.postMessage(workerInit, transfer || []);
  fillChrome(); status(`${CH.esc(M.short || DS.name)} loaded. Streaming expression.`, true);
}
function fillChrome() { /* every header/footer string comes from the registry + manifest */
  const G = M.genes.length, OV = M.overview;
  document.title = DS.tab_title || `Artemis Spatial Workbench · ${DS.name}`;
  const brandEm = $(".brand em"); if (brandEm) brandEm.textContent = DS.name;
  const sw = $("#modeSw");
  const sibs = REG && REG.datasets && REG.datasets.length > 1 ? REG.datasets : null;
  const focusBtn = `<button data-m="section" class="on" title="${CH.esc(M.short)} workbench (A)"><b>${sibs ? "Workbench" : CH.esc(M.short)}</b><span><em id="dsN">${fmt(N)}</em> cells · ${G} genes</span></button>`;
  sw.innerHTML = OV ? `<button data-m="atlas" title="All ${OV.sections} ${M.noun}s (A)"><b>${CH.esc(OV.label || "Overview")}</b><span>${(OV.n / 1e6).toFixed(2)}M cells · ${OV.sections} ${M.noun}s</span></button>` + focusBtn : focusBtn;
  $$("#modeSw button").forEach(b => b.onclick = () => setMode(b.dataset.m));
  if (sibs) { /* every packed section/dataset, switchable from the header */
    const sel = document.createElement("select"); sel.id = "dsSel"; sel.title = "Switch section / dataset";
    const opt = d => `<option value="${CH.esc(d.slug)}"${d.slug === DS.slug ? " selected" : ""} title="${CH.esc(d.name || "")}">${CH.esc(d.short || d.name || d.slug)}</option>`;
    const grps = []; const byCoh = new Map(); /* group the switcher by cohort/study, registry order */
    for (const d of sibs) { const k = d.cohort || d.name || ""; if (!byCoh.has(k)) { const g = { k, items: [] }; byCoh.set(k, g); grps.push(g); } byCoh.get(k).items.push(d); }
    sel.innerHTML = grps.length > 1 ? grps.map(g => `<optgroup label="${CH.esc(g.k)}">${g.items.map(opt).join("")}</optgroup>`).join("") : sibs.map(opt).join("");
    sel.onchange = () => { const q = new URLSearchParams(location.search); q.set("ds", sel.value); if (!q.has("skip")) q.set("skip", ""); location.search = q.toString(); };
    sw.appendChild(sel); }
  const intro = $("#intro .load div:last-child"); if (intro) intro.firstChild.textContent = OV ? `Loading ${(OV.n / 1e6).toFixed(2)} million cells ` : `Loading ${fmt(N)} cells `;
  const cred = $("footer .src"); if (cred) cred.innerHTML = `Data: ${CH.esc(M.citation ? M.citation.text : M.source || "")} · Built by <a href="https://artemislabs.bio" target="_blank" rel="noopener">Artemis Biolabs</a> · public data only`;
  const gq = $("#geneQ"); if (gq) gq.placeholder = `Search ${G} genes, e.g. ${M.quick_genes && M.quick_genes[0] || M.genes[0]}`;
  { const ls = TLs.length ? TLs : RLs; $("#levelSel").innerHTML = ls.map(l => `<option value="${CH.esc(l.key)}">${CH.esc(l.label)}</option>`).join(""); if (ls.some(l => l.key === S.paint.level)) $("#levelSel").value = S.paint.level; }
  const tt = $(".tool[data-tool=selection] span"); if (tt) tt.textContent = `Composition and all ${G} genes, lasso vs rest`;
}
function bounds(P) { let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (let i = 0; i < P.length; i += 2) { const x = P[i], y = P[i + 1]; if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; } return [x0, x1, y0, y1]; }
async function geneValues(g) {
  if (geneCache.has(g)) return geneCache.get(g);
  if (!M.expr_chunks) { const m = await call("gene", { g }); geneCache.set(g, m.v); return m.v; }
  const ch = M.expr_chunks.find(c => g >= c.g0 && g < c.g1);
  if (!ch.p) ch.p = bin(DS.dir + "/" + ch.file).then(b => new Uint8Array(b));
  const blk = await ch.p; const v = blk.subarray((g - ch.g0) * N, (g - ch.g0 + 1) * N); geneCache.set(g, v); return v;
}
function p99(v) { const h = new Uint32Array(256); for (let i = 0; i < v.length; i++) h[v[i]]++; let c = 0, t = v.length * 0.99; for (let k = 0; k < 256; k++) { c += h[k]; if (c >= t) return Math.max(k, 4); } return 255; }

/* ---------- paint ---------- */
let CUR = { vals: null, lut: null };
async function applyPaint(animate = true) {
  const p = S.paint; let vals = new Float32Array(N), lut;
  if (p.kind === "cat") { if (!M.labels[p.level]) { p.level = PL; S.paint = p; } const li = LI[p.level]; for (let i = 0; i < N; i++) vals[i] = LAB[LL * i + li]; lut = lutCategorical(M.labels[p.level].map(l => l.rgb)); }
  else if (p.kind === "gene") { const v = await geneValues(p.g); const top = p99(v); p.top = top; for (let i = 0; i < N; i++) vals[i] = Math.min(1023, v[i] / top * 1023); lut = lutRamp(); }
  else if (p.kind === "two") { const a = await geneValues(p.g), b = await geneValues(p.g2); const ta = p99(a), tb = p99(b); p.top = ta; p.top2 = tb; for (let i = 0; i < N; i++) vals[i] = Math.min(31, Math.round(a[i] / ta * 31)) * 32 + Math.min(31, Math.round(b[i] / tb * 31)); lut = lutTwoGene(); }
  CUR = { vals, lut }; tissue.paint(vals, lut, animate); if (umap) umap.paint(vals, lut, animate); updateFlags(); legend(); lens();
}
function updateFlags() {
  const p = S.paint; const hid = p.kind === "cat" ? (S.hidden[p.level] || {}) : {}; const li = LI[p.level || PL];
  let any = false; for (let i = 0; i < N; i++) { let f = 0; if (S.selA && S.selA[i]) f |= 1; if (S.selB && S.selB[i]) f |= 2; if (p.kind === "cat" && hid[LAB[LL * i + li]]) f |= 4; if (S.hi && S.hi[i]) f |= 8; FLAGS[i] = f; }
  any = !!(S.selA || S.selB || S.hi); tissue.setFlags(FLAGS, any); if (umap) umap.setFlags(FLAGS, any);
}
function legend() {
  const box = $("#legend"); const p = S.paint; box.innerHTML = "";
  if (p.kind === "gene") { const g = CH.esc(M.genes[p.g]); box.innerHTML = `<div class="cbar"><div class="cb-t"><i>${g}</i> <span class="mut">log2 expression</span></div><div class="cb-r" style="background:linear-gradient(90deg,${[0, .2, .4, .6, .8, 1].map(t => "rgb(" + rampAt(t).join(",") + ")").join(",")})"></div><div class="cb-l mono"><span>0</span><span>${(p.top / M.expr_scale).toFixed(1)} (99th pct)</span></div><div class="mut sm">${(M.gene_frac[p.g] * 100).toFixed(1)}% of cells detect it · mean ${M.gene_mean[p.g].toFixed(2)}</div></div>`; return; }
  if (p.kind === "two") { const gA = CH.esc(M.genes[p.g]), gB = CH.esc(M.genes[p.g2]); box.innerHTML = `<div class="cbar"><div class="cb-t"><i style="color:#ff6a5c">${gA}</i> + <i style="color:#4fe3e0">${gB}</i></div><div class="two"><span style="background:#ff2a2a"></span>${gA} only <span style="background:#1ee0f0"></span>${gB} only <span style="background:#fff"></span>both</div><div class="mut sm">Each channel scaled to its 99th percentile.</div></div>`; return; }
  const labs = M.labels[p.level], li = LI[p.level]; const cnt = new Uint32Array(labs.length); for (let i = 0; i < N; i++) { const l = LAB[LL * i + li]; if (l < labs.length) cnt[l]++; }
  const hid = S.hidden[p.level] || (S.hidden[p.level] = {});
  const order = labs.map((l, i) => i).filter(i => cnt[i] > 0); if (p.level === "structure" || p.level === "subclass") order.sort((a, b) => cnt[b] - cnt[a]);
  const head = el("div", "lg-h", `<span>${order.length} ${LEVELS[p.level].toLowerCase()} groups</span><span class="sp"></span><button class="lnk" id="lgAll">all</button><button class="lnk" id="lgNone">none</button>`); box.append(head);
  const list = el("div", "lg-l"); order.forEach(i => { const r = el("div", "lg-r" + (hid[i] ? " off" : ""), `<i style="background:rgb(${labs[i].rgb.join(",")})"></i><span class="nm">${CH.esc(labs[i].name)}</span><span class="ct mono">${fmt(cnt[i])}</span>`);
    r.title = "Click to hide or show. Alt-click to show only this group."; r.onclick = ev => { if (ev.altKey) { order.forEach(j => hid[j] = j !== i); } else hid[i] = !hid[i]; updateFlags(); legend(); lens(); }; list.append(r); });
  box.append(list); $("#lgAll").onclick = () => { order.forEach(j => hid[j] = false); updateFlags(); legend(); lens(); }; $("#lgNone").onclick = () => { order.forEach(j => hid[j] = true); updateFlags(); legend(); lens(); };
}
function buildGeneSearch() {
  const dl = $("#geneList"); dl.innerHTML = M.genes.map(g => `<option value="${CH.esc(g)}">`).join("");
  const go = () => { const v = $("#geneQ").value.trim().toLowerCase(); const g = M.genes.findIndex(x => x.toLowerCase() === v); if (g < 0) { toast(`"${CH.esc($("#geneQ").value)}" is not on the ${M.genes.length}-gene panel.`); return; } paintGene(g); };
  $("#geneQ").addEventListener("change", go); $("#geneQ").addEventListener("keydown", e => { if (e.key === "Enter") go(); });
  const quick = (M.quick_genes || []).filter(g => M.genes.includes(g)).slice(0, 8);
  $("#geneQuick").innerHTML = quick.map(g => `<button class="chip" data-g="${M.genes.indexOf(g)}"><i>${CH.esc(g)}</i></button>`).join(""); $$("#geneQuick .chip").forEach(b => b.onclick = () => paintGene(+b.dataset.g));
}
function paintGene(g) { S.paint = { kind: "gene", g, level: S.paint.level }; $("#geneQ").value = M.genes[g]; setTab("gene"); applyPaint(); note("paint", `sc.pl.embedding(ad, basis="spatial", color="${M.genes[g]}", vmax="p99")`, `colour ramp 0 to 99th percentile`); }
function paintTwo(g, g2) { S.paint = { kind: "two", g, g2, level: S.paint.level }; setTab("gene"); applyPaint(); note("paint", `sc.pl.embedding(ad, basis="spatial", color=["${M.genes[g]}", "${M.genes[g2]}"])  # red/cyan blend in-app`, "two-channel blend"); }
function setTab(t) { $$("#ptabs button").forEach(b => b.classList.toggle("on", b.dataset.t === t)); $("#levelSel").style.display = t === "gene" ? "none" : ""; $("#geneBox").style.display = t === "gene" ? "" : "none"; }

/* ---------- lens: recount what is on screen ---------- */
function lens() {
  if (S.mode === "atlas") return lensAtlas(); if (!tissue) return;
  const [x0, x1, y0, y1] = tissue.viewBounds(); const p = S.paint; const li = LI[p.level || PL]; const labs = M.labels[p.level || PL]; const cnt = new Uint32Array(labs.length); let n = 0;
  for (let i = 0; i < N; i++) { const x = XY[2 * i], y = XY[2 * i + 1]; if (x < x0 || x > x1 || y < y0 || y > y1 || (FLAGS[i] & 4)) continue; n++; const l = LAB[LL * i + li]; if (l < cnt.length) cnt[l]++; }
  const top = [...cnt.keys()].sort((a, b) => cnt[b] - cnt[a]).slice(0, 4).filter(i => cnt[i] > 0);
  $("#lensN").textContent = fmt(n); $("#lensBar").innerHTML = top.map(i => `<i style="flex:${cnt[i]};background:rgb(${labs[i].rgb.join(",")})" title="${CH.esc(labs[i].name)}: ${fmt(cnt[i])}"></i>`).join("") + `<i style="flex:${Math.max(0, n - top.reduce((s, i) => s + cnt[i], 0))};background:#2a313b"></i>`;
  scaleBar(tissue, $("#sbT"));
}
function scaleBar(v, node) { const target = 110 / v.cam.s; const steps = [0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20]; let L = steps[0]; for (const s of steps) if (s <= target) L = s;
  node.innerHTML = `<i style="width:${(L * v.cam.s).toFixed(0)}px"></i><span>${L < 1 ? Math.round(L * 1000) + " µm" : L + " mm"}</span>`; }

/* ---------- live lasso HUD: count cells while the circle is still being drawn ---------- */
let lassoHudT = 0;
function liveLasso(view, name, lasso, e) {
  const now = performance.now(); if (now - lassoHudT < 120 || lasso.pts.length < 3) return; lassoHudT = now;
  const poly = lasso.pts.map(q => view.toWorld(q[0], q[1]));
  const P = name === "tissue" ? XY : UM; if (!P || !N) return;
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const q of poly) { x0 = Math.min(x0, q[0]); x1 = Math.max(x1, q[0]); y0 = Math.min(y0, q[1]); y1 = Math.max(y1, q[1]); }
  const step = Math.max(1, Math.round(N / 60000)); let n = 0; /* subsampled estimate keeps 60fps on 300k-cell sections */
  for (let i = 0; i < N; i += step) { const x = P[2 * i], y = P[2 * i + 1]; if (x < x0 || x > x1 || y < y0 || y > y1) continue; if (FLAGS[i] & 4) continue; if (pointInPoly(x, y, poly)) n++; }
  const d = $("#lassoHud"); if (!d) return;
  d.textContent = `${step > 1 ? "~" : ""}${fmt(n * step)} cells`; d.className = lasso.which === "B" ? "b" : "";
  d.style.display = "block"; d.style.left = (e.clientX + 14) + "px"; d.style.top = (e.clientY - 30) + "px";
}
function hideLassoHud() { const d = $("#lassoHud"); if (d) d.style.display = "none"; }

/* ---------- magnifier mode (M): a live circular probe under the cursor ---------- */
let magT = 0;
function toggleMag() {
  if (S.mag) return magOff();
  if (S.mode === "atlas") { toast("The magnifier works in the workbench view. Press <kbd>A</kbd> to leave the overview."); return; }
  S.mag = { r: ((M.tb ? M.tb[1] - M.tb[0] : 10) / 18), x: null, y: null, pane: "tissue" };
  setLasso(null); $$(".pane-c").forEach(c => c.classList.add("mag"));
  toast("Magnifier on. Move over the tissue; <b>wheel</b> resizes the probe, <b>click</b> runs the full statistics, <kbd>M</kbd> or <kbd>Esc</kbd> exits.");
}
function magOff() { S.mag = null; hideLassoHud(); $$(".pane-c").forEach(c => c.classList.remove("mag")); drawOverlay("tissue"); drawOverlay("umap"); }
function magMove(view, name, p, e) {
  const w = view.toWorld(p[0], p[1]); S.mag.x = w[0]; S.mag.y = w[1]; S.mag.pane = name; drawOverlay(name);
  const now = performance.now(); if (now - magT < 110) return; magT = now;
  const P = name === "tissue" ? XY : UM, r = S.mag.r, r2 = r * r, li = LI[PL], labs = M.labels[PL];
  const cnt = new Uint32Array(labs.length); let n = 0;
  const x0 = w[0] - r, x1 = w[0] + r, y0 = w[1] - r, y1 = w[1] + r;
  for (let i = 0; i < N; i++) { const x = P[2 * i], y = P[2 * i + 1]; if (x < x0 || x > x1 || y < y0 || y > y1) continue; const dx = x - w[0], dy = y - w[1]; if (dx * dx + dy * dy > r2) continue; if (FLAGS[i] & 4) continue; n++; const l = LAB[LL * i + li]; if (l < cnt.length) cnt[l]++; }
  const top = [...cnt.keys()].sort((a, b) => cnt[b] - cnt[a]).slice(0, 3).filter(i => cnt[i] > 0);
  const d = $("#lassoHud"); if (!d) return;
  d.innerHTML = `<b>${fmt(n)}</b> cells` + top.map(i => ` · <i style="background:rgb(${labs[i].rgb.join(",")})"></i>${CH.esc(labs[i].name.slice(0, 14))} ${n ? Math.round(100 * cnt[i] / n) : 0}%`).join("");
  d.className = "mag"; d.style.display = "block"; d.style.left = (e.clientX + 16) + "px"; d.style.top = (e.clientY - 34) + "px";
}
function commitMag(view, name) {
  const m = S.mag, poly = []; for (let k = 0; k <= 47; k++) { const a = k / 48 * 2 * Math.PI; poly.push([m.x + m.r * Math.cos(a), m.y + m.r * Math.sin(a)]); }
  magOff(); finishLasso(poly, name, "A");
}

/* ---------- movable selections: grab a finished lasso and drag it; stats follow live ---------- */
let polyDrag = null, polyT = 0;
const liveCmp = { busy: false, t: 0 };
function polyHit(view, name, p) {
  const w = view.toWorld(p[0], p[1]);
  if (S.polyB && S.polyPaneB === name && pointInPoly(w[0], w[1], S.polyB)) return "B";
  if (S.polyA && S.polyPane === name && pointInPoly(w[0], w[1], S.polyA)) return "A";
  return null;
}
function polyMask(poly, pane) {
  const P = pane === "tissue" ? XY : UM;
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const q of poly) { x0 = Math.min(x0, q[0]); x1 = Math.max(x1, q[0]); y0 = Math.min(y0, q[1]); y1 = Math.max(y1, q[1]); }
  const hidOn = S.paint.kind === "cat"; const sel = new Uint8Array(N); let n = 0;
  for (let i = 0; i < N; i++) { const x = P[2 * i], y = P[2 * i + 1]; if (x < x0 || x > x1 || y < y0 || y > y1) continue; if (hidOn && (FLAGS[i] & 4)) continue; if (pointInPoly(x, y, poly)) { sel[i] = 1; n++; } }
  return [sel, n];
}
function liveCompareTick() {
  if (!S.workerReady || liveCmp.busy || performance.now() - liveCmp.t < 700 || N > 400000) return;
  liveCmp.busy = true;
  GROUP.fill(0); for (let i = 0; i < N; i++) { if (S.selA && S.selA[i]) GROUP[i] = 1; else if (S.selB && S.selB[i]) GROUP[i] = 2; }
  const lvv = $("#levelSel").value; const level = TLs.some(l => l.key === lvv) ? lvv : PL;
  const ab = !!(S.selA && S.selB);
  call("compare", { groupOf: GROUP, gA: 1, gB: ab ? 2 : -1, level }).then(m => {
    liveCmp.busy = false; liveCmp.t = performance.now();
    if (ab) { S.lastAB = m; renderCompare(m, "A", "B"); } else { S.lastA = m; renderCompare(m, "A", "rest"); }
  }).catch(() => { liveCmp.busy = false; });
}
function polyDragTick(view, name, e) {
  const now = performance.now(); if (now - polyT < 160) return; polyT = now;
  const which = polyDrag.which, poly = which === "B" ? S.polyB : S.polyA;
  const [sel, n] = polyMask(poly, name);
  if (which === "B") S.selB = sel; else S.selA = sel;
  updateFlags();
  const d = $("#lassoHud"); if (d) { d.textContent = `${fmt(n)} cells`; d.className = which === "B" ? "b" : ""; d.style.display = "block"; d.style.left = (e.clientX + 14) + "px"; d.style.top = (e.clientY - 30) + "px"; }
  liveCompareTick();
}

/* ---------- pane interaction: pan, zoom, lasso, hover ---------- */
function hookPane(view, ov, name) {
  const c = view.c; let drag = null, lasso = null, last = null, vel = [0, 0], downP = null;
  const pos = e => { const r = c.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  c.addEventListener("wheel", e => { e.preventDefault(); const [x, y] = pos(e); if (S.mag && !e.ctrlKey) { S.mag.r = Math.max(1e-4, S.mag.r * Math.exp(-e.deltaY * 0.0014)); magMove(view, name, [x, y], e); return; } view.zoomAt(x, y, Math.exp(-e.deltaY * (e.ctrlKey ? 0.01 : 0.0022))); }, { passive: false });
  c.addEventListener("pointerdown", e => { try { c.setPointerCapture(e.pointerId); } catch (_) {} const p = pos(e); downP = p;
    if (S.lasso || e.shiftKey) { lasso = { pts: [p], which: e.altKey || S.lasso === "B" ? "B" : "A" }; S.drawing = { name, lasso }; }
    else { const hp = !S.mag && polyHit(view, name, p); if (hp) { polyDrag = { which: hp, p0: view.toWorld(p[0], p[1]), poly0: (hp === "B" ? S.polyB : S.polyA).map(q => q.slice()) }; c.classList.add("grab"); if (S.tool === "selection" || S.tool === "region") setRtab("res"); return; }
      drag = p; last = { p, t: performance.now() }; vel = [0, 0]; c.classList.add("grab"); } });
  c.addEventListener("pointermove", e => { const p = pos(e);
    if (lasso) { lasso.pts.push(p); drawOverlay(name); liveLasso(view, name, lasso, e); return; }
    if (polyDrag) { const w = view.toWorld(p[0], p[1]); const dx = w[0] - polyDrag.p0[0], dy = w[1] - polyDrag.p0[1]; const np = polyDrag.poly0.map(q => [q[0] + dx, q[1] + dy]); if (polyDrag.which === "B") { S.polyB = np; } else { S.polyA = np; } drawOverlay(name); polyDragTick(view, name, e); return; }
    if (drag) { const dx = p[0] - drag[0], dy = p[1] - drag[1]; view.panBy(dx, dy); const t = performance.now(); vel = [dx / Math.max(1, t - last.t) * 16, dy / Math.max(1, t - last.t) * 16]; last = { p, t }; drag = p; return; }
    if (S.mag) { magMove(view, name, p, e); return; }
    hover(view, name, p, e); });
  c.addEventListener("pointerup", e => { c.classList.remove("grab"); const p = pos(e);
    if (polyDrag) { const pd = polyDrag; polyDrag = null; hideLassoHud(); const poly = pd.which === "B" ? S.polyB : S.polyA; finishLasso(poly, name, pd.which); return; }
    if (S.mag && downP && Math.hypot(p[0] - downP[0], p[1] - downP[1]) < 5 && S.mag.x != null) { commitMag(view, name); drag = null; return; }
    if (lasso) { const poly = lasso.pts.map(q => view.toWorld(q[0], q[1])); S.drawing = null; const w = lasso.which; lasso = null; if (poly.length > 4) finishLasso(poly, name, w); else { drawOverlay(name); hideLassoHud(); } return; }
    if (drag && Math.hypot(vel[0], vel[1]) > 2) { let k = 0; const glide = () => { vel = vel.map(v => v * 0.9); view.panBy(vel[0], vel[1]); if (++k < 30 && Math.hypot(vel[0], vel[1]) > 0.3) requestAnimationFrame(glide); }; requestAnimationFrame(glide); }
    drag = null; });
  c.addEventListener("pointercancel", () => { c.classList.remove("grab"); if (lasso) { S.drawing = null; lasso = null; drawOverlay(name); hideLassoHud(); } if (polyDrag) { polyDrag = null; hideLassoHud(); } drag = null; });
  c.addEventListener("pointerleave", () => { $("#tip").classList.remove("on"); S.hover = -1; drawOverlay("tissue"); drawOverlay("umap"); });
  c.addEventListener("dblclick", e => { const [x, y] = pos(e); view.zoomAt(x, y, 2.2); });
  new ResizeObserver(() => { view.resize(); ov.width = ov.clientWidth * view.dpr; ov.height = ov.clientHeight * view.dpr; drawOverlay(name); }).observe(c);
}
function hover(view, name, p, e) {
  if (S.mode !== "section") return;
  const w = view.toWorld(p[0], p[1]); const r = 8 / view.cam.s; const id = (name === "tissue" ? gridT : gridU).nearest(w[0], w[1], r);
  S.hover = id; drawOverlay("tissue"); drawOverlay("umap"); const tip = $("#tip");
  if (id < 0 || (FLAGS[id] & 4)) { tip.classList.remove("on"); return; }
  const L = lv => { const l = LAB[LL * id + LI[lv]]; return l < M.labels[lv].length ? M.labels[lv][l].name : "unassigned"; };
  let gv = ""; if (S.paint.kind === "gene" && geneCache.has(S.paint.g)) gv = `<div><b><i>${CH.esc(M.genes[S.paint.g])}</i></b> ${(geneCache.get(S.paint.g)[id] / M.expr_scale).toFixed(2)} log2</div>`;
  const pLab = M.labels[PL][LAB[LL * id + LI[PL]]];
  const tLines = TLs.map((l, i) => `<div class="${i ? "mut" : ""}">${CH.esc(L(l.key))}</div>`).join("");
  const rLines = RLs.length ? `<div class="mut">${RLs.map(l => CH.esc(L(l.key))).join(" · ")}</div>` : "";
  tip.innerHTML = `<div class="tt-h"><i style="background:rgb(${pLab ? pLab.rgb.join(",") : "90,90,90"})"></i>cell ${fmt(id)}</div>${tLines}${rLines}${gv}<div class="mut mono">x ${XY[2 * id].toFixed(3)} mm · y ${XY[2 * id + 1].toFixed(3)} mm</div>`;
  tip.style.left = (e.clientX + 16) + "px"; tip.style.top = (e.clientY + 12) + "px"; tip.classList.add("on");
}
/* ---------- H&E underlay (datasets with manifest.image, e.g. Visium) ---------- */
let HE = null;
function setupHE() {
  if (!M.image || !M.image.src) return;
  const pane = $("#ovT").parentElement;
  const cv = document.createElement("canvas"); cv.id = "heT"; pane.insertBefore(cv, pane.firstChild);
  HE = { on: false, img: new Image(), x0: +M.image.x0 || 0, y0: +M.image.y0 || 0, x1: +M.image.x1 || 1, y1: +M.image.y1 || 1 };
  HE.img.src = DATA + (DS.dir ? DS.dir + "/" : "") + String(M.image.src).replace(/[^\w./-]/g, "");
  HE.img.onload = () => drawOverlay("tissue");
  const btn = document.createElement("button"); btn.id = "heBtn"; btn.textContent = "H&E";
  btn.title = String(M.image.label || "H&E underlay").replace(/[<>"'&]/g, "");
  pane.appendChild(btn);
  btn.onclick = () => {
    HE.on = !HE.on; btn.classList.toggle("on", HE.on); if (HE.on && M.image && M.image.label) toast(M.image.label);
    tissue.transparent = HE.on; tissue.c.classList.toggle("glass", HE.on); tissue.dirty = true; drawOverlay("tissue");
    note("H&E underlay", `sc.pl.spatial(ad, img_key="lowres", alpha_img=${HE.on ? "1.0" : "0.0"})  # spaceranger tissue image`, HE.on ? "underlay on" : "underlay off");
  };
}
function drawHE(view) {
  const cv = $("#heT"); if (!cv) return;
  const ov = $("#ovT");
  if (cv.width !== ov.width || cv.height !== ov.height) { cv.width = ov.width; cv.height = ov.height; }
  const g = cv.getContext("2d");
  g.setTransform(1, 0, 0, 1, 0, 0); g.clearRect(0, 0, cv.width, cv.height);
  if (!HE || !HE.on || !HE.img.complete || !HE.img.naturalWidth) return;
  const d = view.dpr, a = view.toScreen(HE.x0, HE.y0), b = view.toScreen(HE.x1, HE.y1);
  g.setTransform(d * (b[0] - a[0]) / HE.img.naturalWidth, 0, 0, d * (b[1] - a[1]) / HE.img.naturalHeight, d * a[0], d * a[1]);
  g.imageSmoothingEnabled = true; g.drawImage(HE.img, 0, 0);
}
function drawOverlay(name) {
  const view = name === "tissue" ? tissue : name === "umap" ? umap : atlasView; if (!view) return; const ov = name === "tissue" ? $("#ovT") : $("#ovU"); if (S.mode === "atlas" && name === "tissue") return drawAtlasOverlay();
  if (name === "tissue") drawHE(view);
  const g = ov.getContext("2d"), d = view.dpr; g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, ov.width, ov.height);
  const poly = (P, col, dash) => { if (!P || P.length < 2) return; g.beginPath(); P.forEach((q, i) => { const s = view.toScreen(q[0], q[1]); i ? g.lineTo(s[0], s[1]) : g.moveTo(s[0], s[1]); }); g.closePath(); g.lineWidth = 2; g.strokeStyle = col; g.setLineDash(dash ? [6, 5] : []); g.shadowColor = col; g.shadowBlur = 8; g.stroke(); g.shadowBlur = 0; g.setLineDash([]); };
  if (S.polyPane === name) { poly(S.polyA, "#5ED3C6"); } if (S.polyPaneB === name) poly(S.polyB, "#FFB547");
  if (S.drawing && S.drawing.name === name) { const P = S.drawing.lasso.pts; g.beginPath(); P.forEach((q, i) => i ? g.lineTo(q[0], q[1]) : g.moveTo(q[0], q[1])); g.lineWidth = 2; g.strokeStyle = S.drawing.lasso.which === "B" ? "#FFB547" : "#5ED3C6"; g.setLineDash([5, 4]); g.stroke(); g.setLineDash([]); }
  if (S.mag && S.mag.x != null && S.mag.pane === name) { const c0 = view.toScreen(S.mag.x, S.mag.y); const rp = S.mag.r * view.cam.s; g.beginPath(); g.arc(c0[0], c0[1], rp, 0, 7); g.strokeStyle = "#5ED3C6"; g.lineWidth = 1.6; g.setLineDash([7, 5]); g.shadowColor = "#5ED3C6"; g.shadowBlur = 10; g.stroke(); g.shadowBlur = 0; g.setLineDash([]); }
  if (S.hover >= 0 && S.hover != null) { const P = name === "tissue" ? XY : UM; const s = view.toScreen(P[2 * S.hover], P[2 * S.hover + 1]); g.beginPath(); g.arc(s[0], s[1], 9, 0, 7); g.strokeStyle = "#fff"; g.lineWidth = 1.5; g.stroke(); g.beginPath(); g.arc(s[0], s[1], 14, 0, 7); g.strokeStyle = "rgba(255,255,255,.35)"; g.stroke(); }
  if (name === "tissue") scaleBar(tissue, $("#sbT"));
}
function finishLasso(poly, pane, which) {
  const P = pane === "tissue" ? XY : UM; let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; poly.forEach(q => { x0 = Math.min(x0, q[0]); x1 = Math.max(x1, q[0]); y0 = Math.min(y0, q[1]); y1 = Math.max(y1, q[1]); });
  const t0 = performance.now(); const sel = new Uint8Array(N); let n = 0; const hidOn = S.paint.kind === "cat";
  for (let i = 0; i < N; i++) { const x = P[2 * i], y = P[2 * i + 1]; if (x < x0 || x > x1 || y < y0 || y > y1) continue; if (hidOn && (FLAGS[i] & 4)) continue; if (pointInPoly(x, y, poly)) { sel[i] = 1; n++; } }
  if (n < 10) { toast("That lasso holds fewer than 10 visible cells. Draw a larger region."); drawOverlay(pane); return; }
  let area = 0; if (pane === "tissue") { for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) area += (poly[j][0] + poly[i][0]) * (poly[j][1] - poly[i][1]); area = Math.abs(area) / 2; }
  if (which === "B") { S.selB = sel; S.polyB = poly; S.polyPaneB = pane; S.areaB = area; } else { S.selA = sel; S.polyA = poly; S.polyPane = pane; S.areaA = area; }
  S.hi = null; setLasso(null); updateFlags(); drawOverlay("tissue"); drawOverlay("umap");
  hideLassoHud();
  { const basis = pane === "tissue" ? "spatial" : "X_umap", vn = which === "B" ? "inB" : "inA";
    const pv = poly.map(q => `[${q[0].toFixed(3)}, ${q[1].toFixed(3)}]`);
    const mk = pts => `from matplotlib.path import Path\npoly_${which} = np.array([${pts}])\n${vn} = Path(poly_${which}).contains_points(ad.obsm["${basis}"])  # ${fmt(n)} cells`;
    note("lasso " + which, mk(pv.slice(0, 3).join(", ") + `, …${pv.length - 3} more  # copy for all ${pv.length} vertices`), `${fmt(n)} cells in ${(performance.now() - t0).toFixed(0)} ms`, null, mk(pv.join(", ")));
  }
  if (S.selA && S.selB) runCompare("AB"); else runCompare("A");
}
function setLasso(m) { S.lasso = m; $("#bLasso").classList.toggle("on", m === "A"); $("#bLassoB").classList.toggle("on", m === "B"); $$(".pane-c").forEach(c => c.classList.toggle("lassoing", !!m)); }
function clearSel() { S.selA = S.selB = S.polyA = S.polyB = S.hi = null; S.polyPane = S.polyPaneB = null; updateFlags(); drawOverlay("tissue"); drawOverlay("umap"); showTool(S.tool === "selection" ? "selection" : S.tool); }

/* ---------- workbench tools ---------- */
function showTool(t) { S.tool = t; $$(".tool").forEach(b => b.classList.toggle("on", b.dataset.tool === t)); setRtab("res"); ({ selection: toolSelection, nhood: toolNhood, coexpr: toolCoexpr, region: toolRegion })[t](); }
function panel(title, q, body) { $("#res").innerHTML = `<div class="rh"><div class="rt">${title}</div><div class="rq">${q}</div></div>${body}`; }
function svgBlock(id, svg, cap) { return `<figure class="fig" id="${id}"><div class="fig-t"><span>${cap}</span><span class="sp"></span><button class="lnk" data-svg="${id}">SVG</button><button class="lnk" data-png="${id}">PNG</button></div><div class="fig-b">${svg}</div></figure>`; }
function wireFigs() { $$("[data-svg]").forEach(b => b.onclick = () => dlSvg($("#" + b.dataset.svg + " svg"), b.dataset.svg)); $$("[data-png]").forEach(b => b.onclick = () => svgToPng($("#" + b.dataset.png + " svg"), b.dataset.png)); }
function toolSelection() {
  if (!S.selA) { panel("Selection statistics", `Which cells and genes set a region apart from the rest of the ${M.noun || "section"}?`, `<div class="empty"><div class="em-i">&#10551;</div><p>Press <kbd>L</kbd> or hold <kbd>Shift</kbd> and drag on the tissue or the UMAP to lasso cells.</p><p class="mut">The selection is compared with every other cell: composition by exact hypergeometric test, all ${M.genes.length} genes by Wilcoxon rank-sum, Benjamini-Hochberg corrected. It runs in a browser worker in well under a second.</p><p class="mut">Add a second lasso with <kbd>B</kbd> to compare region A with region B.</p></div>`); return; }
  if (S.lastA) renderCompare(S.lastA, "A", "rest");
}
async function runCompare(kind, tries) {
  if (!S.workerReady) { if ((tries || 0) > 60) { toast("The stats engine never became ready. Reload the page."); return; } if (!(tries % 6)) toast("The stats engine is still streaming the expression matrix. One moment."); setTimeout(() => runCompare(kind, (tries || 0) + 1), 700); return; }
  try {
  GROUP.fill(0); for (let i = 0; i < N; i++) { if (S.selA && S.selA[i]) GROUP[i] = 1; else if (S.selB && S.selB[i]) GROUP[i] = 2; }
  const lvv = $("#levelSel").value; const level = TLs.some(l => l.key === lvv) ? lvv : PL;
  status(`Testing ${M.genes.length} genes`, true);
  showToolResult(kind === "AB" ? "region" : "selection", () => panel(kind === "AB" ? "Region compare" : "Selection statistics", kind === "AB" ? "A vs B — computing now" : "A vs rest — computing now",
    `<div class="live-sk"><div class="sk-bar"></div><p><b>Wilcoxon rank-sum</b> on ${fmt(M.genes.length)} genes across ${fmt(N)} cells, BH-corrected, plus exact hypergeometric composition — running in the worker…</p></div>`));
  if (kind === "AB") { const m = await call("compare", { groupOf: GROUP, gA: 1, gB: 2, level }); S.lastAB = m; note("region compare", `ad.obs["sel"] = np.where(inA, "A", np.where(inB, "B", "rest"))\nsc.tl.rank_genes_groups(ad, "sel", groups=["A"], reference="B", method="wilcoxon")  # BH-corrected\n# composition: per-${level} share, exact hypergeometric (scipy.stats.hypergeom)`, summaryLine(m.res, "A", "B"), m.ms); showToolResult("region", () => renderCompare(m, "A", "B")); }
  else { const m = await call("compare", { groupOf: GROUP, gA: 1, gB: -1, level }); S.lastA = m; note("selection stats", `ad.obs["sel"] = np.where(inA, "A", "rest")\nsc.tl.rank_genes_groups(ad, "sel", groups=["A"], reference="rest", method="wilcoxon")  # BH-corrected\n# composition: per-${level} share, exact hypergeometric (scipy.stats.hypergeom)`, summaryLine(m.res, "A", "rest"), m.ms); showToolResult("selection", () => renderCompare(m, "A", "rest")); }
  status("Ready");
  } catch (err) { status("Ready"); toast(`Comparison failed: ${CH.esc(String(err && err.message || err))}`); }
}
function showToolResult(t, fn) { S.tool = t; $$(".tool").forEach(b => b.classList.toggle("on", b.dataset.tool === t)); setRtab("res"); fn(); }
function summaryLine(res, a, b) { const sig = res.de.genes.filter(g => g.lq < Math.log10(0.05)); const up = sig.filter(g => g.lfc > 0).length; return `${fmt(res.de.n1)} vs ${fmt(res.de.n2)} cells · ${sig.length} genes q &lt; 0.05 (${up} up in ${a})`; }
function describe(res, a, b) { /* computed summary from the test output; no language model */
  const comp = res.comp.rows.filter(r => r.lq < Math.log10(0.05) && r.ratio > 1.5).sort((x, y) => y.k - x.k).slice(0, 2);
  const top = res.de.genes.filter(g => g.lq < Math.log10(0.05) && g.lfc > 0).sort((x, y) => y.auc - x.auc).slice(0, 3);
  const dom = [...res.comp.rows].sort((x, y) => y.k - x.k)[0];
  if (!dom) return `${CH.esc(a)} holds ${fmt(res.de.n1)} cells.`;
  let s = `${CH.esc(a)} holds ${fmt(res.de.n1)} cells; the largest group is <b>${CH.esc(dom.name)}</b> (${(dom.shareA * 100).toFixed(0)}%).`;
  if (comp.length) s += ` Enriched against ${CH.esc(b)}: ${comp.map(r => `<b>${CH.esc(r.name)}</b> ${r.ratio.toFixed(1)}x`).join(", ")}.`;
  if (top.length) s += ` Its sharpest markers are ${top.map(g => `<i>${CH.esc(g.gene)}</i> (AUC ${g.auc.toFixed(2)})`).join(", ")}.`;
  return s; }
function renderCompare(m, a, b) {
  const res = m.res, de = res.de, sig = de.genes.filter(g => g.lq < Math.log10(0.05)); const up = sig.filter(g => g.lfc > 0).sort((x, y) => y.auc - x.auc), dn = sig.filter(g => g.lfc < 0).sort((x, y) => x.auc - y.auc);
  const area = a === "A" && S.polyPane === "tissue" ? S.areaA : 0;
  const stats = `<div class="kpis"><div><b class="mono">${fmt(de.n1)}</b><span>cells in ${a}</span></div><div><b class="mono">${(de.n1 / N * 100).toFixed(1)}%</b><span>of ${M.noun || "section"}</span></div><div><b class="mono">${b !== "rest" ? fmt(de.n2) : area ? fmt(de.n1 / area) : fmt(de.n2)}</b><span>${b !== "rest" ? "cells in " + b : area ? "cells per mm²" : "cells in rest"}</span></div><div><b class="mono">${sig.length}</b><span>genes q &lt; 0.05</span></div></div>`;
  const comp = res.comp.rows.slice(0, 12);
  const tbl = (arr, dir) => `<table class="gt"><thead><tr><th>gene</th><th>log2FC</th><th>AUC</th><th>% ${a}</th><th>% ${b}</th><th>q</th></tr></thead><tbody>${arr.slice(0, 10).map(g => `<tr data-g="${g.g}"><td><i>${g.gene}</i></td><td class="mono ${dir}">${g.lfc > 0 ? "+" : ""}${g.lfc.toFixed(2)}</td><td class="mono">${g.auc.toFixed(2)}</td><td class="mono">${(g.pctA * 100).toFixed(0)}</td><td class="mono">${(g.pctB * 100).toFixed(0)}</td><td class="mono">${CH.fmtP(g.lq)}</td></tr>`).join("") || `<tr><td colspan="6" class="mut">none at q &lt; 0.05</td></tr>`}</tbody></table>`;
  const title = b === "rest" ? "Selection statistics" : "Region compare";
  panel(title, b === "rest" ? `What sets the lassoed cells apart from the rest of the ${M.noun || "section"}?` : "How do region A and region B differ in cell types and genes?",
    stats + `<div class="answer">${describe(res, a, b)} <span class="mut">(Summary computed from the tests below.)</span></div>`
    + svgBlock("figComp", CH.composition(comp, { w: 356, aLabel: a, bLabel: b }), "Cell-type composition")
    + svgBlock("figVol", CH.volcano(de.genes, { w: 356, h: 250, aLabel: a, bLabel: b, n1: de.n1, n2: de.n2 }), `All ${M.genes.length} genes`)
    + `<div class="sub">Top genes up in ${a} <span class="mut">(click to paint)</span></div>${tbl(up, "up")}<div class="sub">Top genes up in ${b}</div>${tbl(dn, "dn")}`
    + `<div class="meth mut">Wilcoxon rank-sum (Mann-Whitney U, tie-corrected normal approximation) on log2 expression quantized to 0.05 units; two-sided; BH over ${M.genes.length} genes. log2FC is the difference of mean log2 expression. Composition: exact hypergeometric test per ${CH.esc((LEVELS[TLs.some(l => l.key === $("#levelSel").value) ? $("#levelSel").value : PL] || "group").toLowerCase())}, two-sided, BH. Computed in ${m.ms.toFixed(0)} ms in this browser.</div>`);
  $$(".gt tr[data-g]").forEach(r => r.onclick = () => paintGene(+r.dataset.g)); $$("#figVol circle[data-g]").forEach(c => c.onclick = () => paintGene(+c.dataset.g));
  wireFigs();
}
function presentIds(level) { const C = M.labels[level].length, cnt = new Uint32Array(C); for (let i = 0; i < N; i++) { const l = LAB[LL * i + LI[level]]; if (l < C) cnt[l]++; } return [...cnt.keys()].filter(i => cnt[i] >= 50); }
function toolNhood(sel) {
  const C = M.labels[PL].length; const ids = presentIds(PL);
  if (!sel && !M.nhood) { if (S.selA) { $("#res").innerHTML = ""; runNhoodSel(); return; } panel("Neighbourhood enrichment", "Who sits next to whom, more often than chance?", `<div class="empty"><p>This dataset ships no precomputed whole-${M.noun} matrix. Draw a lasso with <kbd>L</kbd>, then run the permutation test on the selection.</p></div>`); return; }
  const z = sel ? sel.res.z : M.nhood.z.flat(); const scope = sel ? `selection A (${fmt(sel.res.n)} cells, ${fmt(sel.res.edges)} contacts, ${sel.res.perms} permutations)` : `whole ${M.noun} (${fmt(N)} cells, ${M.K} nearest neighbours, ${M.nhood.perms} permutations)`;
  const zz = ids.flatMap(a => ids.map(c => z[a * C + c])).filter(v => isFinite(v)); const lim = Math.max(5, Math.round(Math.min(60, quant(zz.map(Math.abs), 0.95))));
  const pairs = []; ids.forEach(a => ids.forEach(c => { if (a < c) pairs.push({ a, c, z: z[a * C + c] }); })); pairs.sort((x, y) => y.z - x.z);
  panel("Neighbourhood enrichment", "Which cell classes sit next to each other more often than chance?",
    `<div class="answer">Scope: ${scope}. Strongest contacts between different groups: ${pairs.slice(0, 3).map(p => `<b>${CH.esc(M.labels[PL][p.a].name)}</b> with <b>${CH.esc(M.labels[PL][p.c].name)}</b> (z ${p.z.toFixed(0)})`).join("; ")}.</div>`
    + `<div class="row"><button class="btn" id="nhSel" ${S.selA ? "" : "disabled"}>Run on selection A</button><button class="btn ghost" id="nhAll" ${M.nhood ? "" : "disabled"}>Whole ${CH.esc(M.noun)}</button></div>`
    + svgBlock("figNh", CH.heatmap(z, C, ids, M.labels[PL], { w: 360, lim, sub: `${fmt(m.res.n)} cells \u00b7 ${fmt(m.res.edges)} contacts \u00b7 label-permutation z` }), `Contact z-scores, ${CH.esc(LEVELS[PL].toLowerCase())} by ${CH.esc(LEVELS[PL].toLowerCase())}`)
    + `<div class="meth mut">For each cell, its ${M.K} nearest neighbours in the ${M.noun} (median nearest-cell distance ${M.nn_med_um.toFixed(1)} µm, computed from the shipped graph). Observed group-to-group contact counts are compared with label permutations (z = (observed - mean) / sd). Click a square to light up the row cells that touch the column group.</div>`);
  $("#nhSel").onclick = runNhoodSel;
  $("#nhAll").onclick = () => toolNhood(null);
  $$("#figNh rect[data-a]").forEach(r => r.onclick = () => lightContacts(+r.dataset.a, +r.dataset.b)); wireFigs();
}
async function runNhoodSel() { if (!S.selA) return; status("Permuting labels", true); let m; try { m = await call("nhood", { mask: S.selA, level: PL, perms: 100 }); } catch (err) { status("Ready"); toast(`Neighbourhood test failed: ${CH.esc(String(err && err.message || err))}`); return; } note("neighbourhood enrichment", `import squidpy as sq\nsq.gr.spatial_neighbors(ad[inA], n_neighs=${M.K})\nsq.gr.nhood_enrichment(ad[inA], cluster_key="${PL}", n_perms=100, seed=0)`, `${fmt(m.res.n)} cells, ${fmt(m.res.edges)} contacts`, m.ms); toolNhood(m); status("Ready"); }
function quant(a, q) { const s = [...a].sort((x, y) => x - y); return s[Math.floor(q * (s.length - 1))] || 1; }
function lightContacts(a, b) {
  const hi = new Uint8Array(N); let n = 0, K = M.K; for (let i = 0; i < N; i++) { if (LAB[LL * i + LI[PL]] !== a) continue; for (let j = 0; j < K; j++) if (LAB[LL * KNN[i * K + j] + LI[PL]] === b) { hi[i] = 1; n++; break; } }
  S.hi = hi; updateFlags(); toast(`${fmt(n)} <b>${CH.esc(M.labels[PL][a].name)}</b> cells touch at least one <b>${CH.esc(M.labels[PL][b].name)}</b> cell. Press Esc to clear.`);
  note("contacts", `nn = ad.obsp["spatial_connectivities"]  # k=${M.K} graph\nsel = (ad.obs["${PL}"] == "${M.labels[PL][a].name}") & (nn @ (ad.obs["${PL}"] == "${M.labels[PL][b].name}").values > 0)`, `${fmt(n)} cells`);
}
function defaultGene() { const q = (M.quick_genes || [])[0]; const i = q ? M.genes.indexOf(q) : -1; return i >= 0 ? i : 0; }
async function toolCoexpr(selRes) {
  const g = S.paint.kind === "gene" || S.paint.kind === "two" ? S.paint.g : defaultGene(); const G = M.genes.length;
  const row = (Mx) => { const r = []; for (let h = 0; h < G; h++) if (h !== g) r.push({ g: h, name: M.genes[h], v: Mx[g * G + h] / 127 }); return r.sort((x, y) => y.v - x.v); };
  let rc, rs = null;
  if (CO_CELL) { rc = row(CO_CELL).slice(0, 12); rs = CO_SP ? row(CO_SP).slice(0, 12) : null; }
  else { /* no baked matrix (in-memory dataset): one worker pass over all cells for this gene */
    if (!toolCoexpr._c) toolCoexpr._c = new Map();
    if (!toolCoexpr._c.has(g)) { status("Correlating genes", true); const ones = new Uint8Array(N).fill(1); const m = await call("coexpr", { mask: ones, g }); toolCoexpr._c.set(g, m.res.r); status("Ready"); }
    rc = toolCoexpr._c.get(g).map((v, h) => ({ g: h, name: M.genes[h], v })).filter(x => x.g !== g).sort((x, y) => y.v - x.v).slice(0, 12);
  }
  let selHtml = ""; if (selRes) { const r = selRes.res.r.map((v, h) => ({ g: h, name: M.genes[h], v })).filter(x => x.g !== g).sort((x, y) => y.v - x.v).slice(0, 12); selHtml = svgBlock("figCoS", CH.bars(r, { w: 356, band: "Co-expression", title: `in selection A (${fmt(selRes.res.n)} cells), Pearson r`, color: "#7c6cf0" }), "Partners inside the selection"); }
  panel("Gene co-expression", `Which genes rise and fall with <i>${CH.esc(M.genes[g])}</i>, cell by cell and across space?`,
    `<div class="row"><input id="coQ" list="geneList" value="${CH.esc(M.genes[g])}" class="inp"><button class="btn" id="coGo">Find partners</button><button class="btn ghost" id="coSel" ${S.selA ? "" : "disabled"}>In selection A</button></div>`
    + (rs ? `<div class="two-col">${svgBlock("figCoC", CH.bars(rc, { w: 176, band: "Cell level", title: "Pearson r" }), "Cell level")}${svgBlock("figCoSp", CH.bars(rs, { w: 176, band: "Spatial", title: `${M.K}-NN smoothed r`, color: "#3b82f6" }), "Spatial")}</div>` : svgBlock("figCoC", CH.bars(rc, { w: 356, band: "Co-expression", title: "per cell, Pearson r" }), "Cell level")) + selHtml
    + `<div class="meth mut">Pearson correlation of log2 expression across all ${fmt(N)} cells${rs ? `, and after averaging each cell with its ${M.K} nearest neighbours, which captures genes that share a tissue domain without sharing a cell (right)` : " (no precomputed spatial smoothing for this dataset)"}. Click a partner to paint both genes at once: red for <i>${CH.esc(M.genes[g])}</i>, cyan for the partner, white where both are high.</div>`);
  const go = () => { const v = $("#coQ").value.trim().toLowerCase(); const h = M.genes.findIndex(x => x.toLowerCase() === v); if (h < 0) return toast("Gene not on the panel."); paintGene(h); setTimeout(() => showTool("coexpr"), 50); };
  $("#coGo").onclick = go; $("#coQ").onkeydown = e => { if (e.key === "Enter") go(); };
  $("#coSel").onclick = async () => { let m; try { m = await call("coexpr", { mask: S.selA, g }); } catch (err) { toast(`Co-expression failed: ${CH.esc(String(err && err.message || err))}`); return; } note("co-expression", `x = ad[inA, "${M.genes[g]}"].X.A.ravel()\nr = np.corrcoef(x, ad[inA].X.T.A)[0, 1:]  # Pearson inside selection A`, `${fmt(m.res.n)} cells x ${M.genes.length} genes`, m.ms); toolCoexpr(m); };
  $$("#res .pick").forEach(p => p.onclick = () => { paintTwo(g, +p.dataset.g); setTimeout(() => showTool("coexpr"), 60); }); wireFigs();
  note("co-expression", `x = ad[:, "${M.genes[g]}"].X.A.ravel()\nr = np.corrcoef(x, ad.X.T.A)[0, 1:]  # Pearson, all cells${rs ? `\n# spatial: same on ${M.K}-NN-smoothed expression` : ""}`, `top partner ${CH.esc(rc[0].name)} r=${rc[0].v.toFixed(2)}${rs ? `; spatial ${CH.esc(rs[0].name)} r=${rs[0].v.toFixed(2)}` : ""}`);
}
function toolRegion() {
  if (!RLs.length) { panel("Region compare", "How do two regions differ in cell types and genes?", `<div class="empty"><p>This dataset carries no region annotation. Draw region A with <kbd>L</kbd> and region B with <kbd>B</kbd> to compare any two areas.</p></div>`); return; }
  const RL = RLs[0], rli = LI[RL.key];
  const divs = M.labels[RL.key].map((d, i) => ({ i, name: d.name })).filter(d => d.name !== "unassigned");
  const cnt = new Uint32Array(M.labels[RL.key].length); for (let i = 0; i < N; i++) { const l = LAB[LL * i + rli]; if (l < cnt.length) cnt[l]++; }
  const picks = divs.filter(d => cnt[d.i] > 200);
  const opts = picks.map(d => `<option value="${d.i}">${CH.esc(d.name)} (${fmt(cnt[d.i])})</option>`).join("");
  panel("Region compare", "How do two regions differ in cell types and genes?",
    `<div class="answer">Draw region A with <kbd>L</kbd> and region B with <kbd>B</kbd>, or pick two groups from the ${CH.esc(RL.label)} annotation.</div>`
    + `<div class="row"><select id="rgA" class="inp">${opts}</select><span class="mut">vs</span><select id="rgB" class="inp">${opts}</select><button class="btn" id="rgGo">Compare</button></div>`
    + (S.lastAB ? `<div class="row"><button class="btn ghost" id="rgLast">Show last A vs B result</button></div>` : ""));
  const byN = [...picks].sort((x, y) => cnt[y.i] - cnt[x.i]); if (byN[0]) $("#rgA").value = byN[0].i; if (byN[1]) $("#rgB").value = byN[1].i;
  $("#rgGo").onclick = () => { const a = +$("#rgA").value, b = +$("#rgB").value; if (a === b) return toast("Pick two different groups.");
    const sA = new Uint8Array(N), sB = new Uint8Array(N); for (let i = 0; i < N; i++) { const l = LAB[LL * i + rli]; if (l === a) sA[i] = 1; else if (l === b) sB[i] = 1; }
    S.selA = sA; S.selB = sB; S.polyA = S.polyB = null; S.polyPane = S.polyPaneB = null; updateFlags(); drawOverlay("tissue"); runCompare("AB"); };
  if (S.lastAB && $("#rgLast")) $("#rgLast").onclick = () => renderCompare(S.lastAB, "A", "B");
}

/* ---------- overview mode: all sections of the cohort ---------- */
const secShort = s => s.short != null ? s.short : String(s.label).split(".").pop();
const isFocus = s => !!(M.overview && s.label === M.overview.focus);
const packedSlug = s => (ATL && ATL.packed && ATL.packed[s.label] && ATL.packed[s.label] !== DS.slug) ? ATL.packed[s.label] : null;
const focusSec = () => ATL && ATL.sections.find(isFocus);
async function loadAtlas() {
  const OV = M.overview; if (ATL || !OV) return; status(`Loading the ${(OV.label || "overview").toLowerCase()}: ${(OV.n / 1e6).toFixed(2)} million cells`, true); $("#atlasLoad").classList.add("on");
  ATL = await (await fetch(DATA + OV.dir + "/" + OV.manifest)).json(); const buf = new Uint8Array(ATL.n * 6); let off = 0, done = 0;
  ATL.lv = ATL.levels || [{ key: "class", label: "Class", items: ATL.classes }, { key: "division", label: "CCF division", items: ATL.divisions }].filter(L => L.items);
  { const t = $("#atlasLoadTxt"); if (t) t.textContent = `Streaming ${(ATL.n / 1e6).toFixed(2)} million cells`; }
  const parts = await Promise.all(ATL.files.map(f => bin(OV.dir + "/" + f.file).then(b => { done++; $("#atlasBar").style.width = (100 * done / ATL.files.length) + "%"; return new Uint8Array(b); })));
  for (const p of parts) { buf.set(p, off); off += p.length; }
  ATLF = buf; const u16 = new Uint16Array(buf.buffer); const [x0, x1, y0, y1] = ATL.bounds;
  atlasView = new PointView($("#cvA"), { ysign: -1, size: 0.012 });
  atlasView.addLayer("atlas", { n: ATL.n, interleaved: buf, pscale: [x1 - x0, y1 - y0], poff: [x0, y0] }); atlasView.use("atlas");
  ATL.lv.forEach(L => L.items.forEach(c => c.rgb = vivid(c.color)));
  atlasView.paint(0, lutCategorical(ATL.lv[0].items.map(c => c.rgb)), false); atlasView.fit(ATL.bounds, 0.03, false);
  const sx = (x1 - x0) / 65535, sy = (y1 - y0) / 65535; ATL.X = i => x0 + u16[3 * i] * sx; ATL.Y = i => y0 + u16[3 * i + 1] * sy;
  hookAtlas(); atlasView.onframe = () => drawAtlasOverlay(); atlasView.onsettle = () => lensAtlas();
  $("#atlasLoad").classList.remove("on"); note("atlas", `ad_all = sc.read_h5ad("${CH.esc(DS.slug)}_overview.h5ad")  # ${fmt(ATL.n)} cells, ${ATL.sections.length} sections`, `${fmt(ATL.n)} cells drawn in one WebGL call`); status(`${M.overview.label || "Overview"}: ${fmt(ATL.n)} cells across ${ATL.sections.length} ${M.noun}s`);
}
function secAt(wx, wy) { const g = ATL.grid; const c = Math.floor((wx - ATL.bounds[0] + 0.3) / g.W), r = Math.floor((wy - ATL.bounds[2] + 0.3) / g.H); return ATL.sections.find(s => Math.abs(s.gx - c * g.W) < 0.01 && Math.abs(s.gy - r * g.H) < 0.01); }
function hookAtlas() {
  const c = atlasView.c; let drag = null, moved = 0; const pos = e => { const r = c.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  c.addEventListener("wheel", e => { e.preventDefault(); const [x, y] = pos(e); atlasView.zoomAt(x, y, Math.exp(-e.deltaY * 0.0022)); }, { passive: false });
  c.addEventListener("pointerdown", e => { try { c.setPointerCapture(e.pointerId); } catch (_) {} drag = pos(e); moved = 0; });
  c.addEventListener("pointermove", e => { const p = pos(e); if (drag) { atlasView.panBy(p[0] - drag[0], p[1] - drag[1]); moved += Math.abs(p[0] - drag[0]) + Math.abs(p[1] - drag[1]); drag = p; return; }
    const w = atlasView.toWorld(p[0], p[1]); const s = secAt(w[0], w[1]); S.atlasHover = s; drawAtlasOverlay(); const tip = $("#tip");
    if (s) { tip.innerHTML = `<div class="tt-h">${CH.esc(M.noun)} ${CH.esc(secShort(s))}</div>${s.desc ? `<div>${CH.esc(s.desc)} <span class="mut">(Artemis call)</span></div>` : ""}<div class="mono">${fmt(s.n)} cells${s.z != null ? ` · z ${s.z} mm` : ""}</div><div class="mut">${isFocus(s) || packedSlug(s) ? `Click to open the full ${M.genes.length}-gene workbench` : "Click to fly in (positions and labels)"}</div>`; tip.style.left = (e.clientX + 16) + "px"; tip.style.top = (e.clientY + 12) + "px"; tip.classList.add("on"); } else tip.classList.remove("on"); });
  c.addEventListener("pointerup", e => { const p = pos(e); drag = null; if (moved > 6) return; const w = atlasView.toWorld(p[0], p[1]); const s = secAt(w[0], w[1]); if (!s) return;
    const b = [ATL.bounds[0] + s.gx - 0.2, ATL.bounds[0] + s.gx + ATL.grid.W - 0.6, ATL.bounds[2] + s.gy - 0.2, ATL.bounds[2] + s.gy + ATL.grid.H - 0.6];
    if (isFocus(s)) { atlasView.fit(b, 0.04); setTimeout(() => setMode("section"), 650); }
    else if (packedSlug(s)) { atlasView.fit(b, 0.04); setTimeout(() => { const u = new URL(location.href); u.searchParams.set("ds", packedSlug(s)); u.searchParams.set("skip", ""); location.href = u.toString(); }, 550); }
    else { atlasView.fit(b, 0.04); const np = ATL.packed ? Object.keys(ATL.packed).length : 1; toast(`${CH.esc(M.noun)} ${CH.esc(secShort(s))}: ${fmt(s.n)} cells${s.desc ? ` · ${CH.esc(s.desc)} (Artemis call)` : ""}. Overview shows positions and labels for all ${ATL.sections.length} ${M.noun}s; the full ${M.genes.length}-gene matrix ships for the ${np} teal ${M.noun}s. More can be packed on request.`); } });
  c.addEventListener("pointerleave", () => $("#tip").classList.remove("on"));
  new ResizeObserver(() => { atlasView.resize(); const ov = $("#ovA"); ov.width = ov.clientWidth * atlasView.dpr; ov.height = ov.clientHeight * atlasView.dpr; drawAtlasOverlay(); }).observe(c);
}
function drawAtlasOverlay() {
  if (!atlasView || !ATL) return; const ov = $("#ovA"), g = ov.getContext("2d"), d = atlasView.dpr; g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, ov.width, ov.height);
  const s = atlasView.cam.s; const tpx = s * ATL.grid.W; if (tpx < 110) return; g.font = `${Math.min(13, 4 + tpx / 60)}px Inter, sans-serif`; g.textAlign = "center";
  for (const sec of ATL.sections) { const [x, y] = atlasView.toScreen(ATL.bounds[0] + sec.gx + ATL.grid.W / 2 - 0.3, ATL.bounds[2] + sec.gy + ATL.grid.H * 0.73); const hot = S.atlasHover === sec, foc = isFocus(sec);
    const pk = foc || !!(ATL.packed && ATL.packed[sec.label]);
    g.fillStyle = hot ? "#fff" : pk ? "#5ED3C6" : "rgba(170,185,195,.75)"; g.fillText(`${secShort(sec)}  ·  ${fmt(sec.n)}${pk ? `  ·  ${M.genes.length} genes` : ""}`, x, y);
    if (sec.desc && tpx > 240) { const f0 = g.font; g.font = `${Math.min(10.5, 3 + tpx / 90)}px Inter, sans-serif`; g.fillStyle = hot ? "rgba(255,255,255,.75)" : "rgba(150,165,175,.65)"; g.fillText(sec.desc, x, y + Math.min(14, 5 + tpx / 60)); g.font = f0; } }
  if (S.atlasHover) { const sec = S.atlasHover; const a = atlasView.toScreen(ATL.bounds[0] + sec.gx - 0.1, ATL.bounds[2] + sec.gy - 0.1), b = atlasView.toScreen(ATL.bounds[0] + sec.gx + ATL.grid.W - 0.7, ATL.bounds[2] + sec.gy + ATL.grid.H - 0.4); g.strokeStyle = "rgba(94,211,198,.7)"; g.lineWidth = 1.2; g.setLineDash([4, 4]); g.strokeRect(a[0], a[1], b[0] - a[0], b[1] - a[1]); g.setLineDash([]); }
  scaleBar(atlasView, $("#sbA"));
}
function lensAtlas() { if (!atlasView) return; const [x0, x1, y0, y1] = atlasView.viewBounds(); const u16 = new Uint16Array(ATLF.buffer); const [bx0, bx1, by0, by1] = ATL.bounds;
  const qx0 = (x0 - bx0) / (bx1 - bx0) * 65535, qx1 = (x1 - bx0) / (bx1 - bx0) * 65535, qy0 = (y0 - by0) / (by1 - by0) * 65535, qy1 = (y1 - by0) / (by1 - by0) * 65535;
  const li = S.atlasPaint || 0; const labs = ATL.lv[li].items; const cnt = new Uint32Array(256); let n = 0; const o = 4 + li;
  for (let i = 0, m = ATL.n; i < m; i++) { const x = u16[3 * i], y = u16[3 * i + 1]; if (x < qx0 || x > qx1 || y < qy0 || y > qy1) continue; n++; cnt[ATLF[6 * i + o]]++; }
  const top = [...cnt.keys()].filter(i => i < labs.length).sort((a, b) => cnt[b] - cnt[a]).slice(0, 4).filter(i => cnt[i] > 0);
  $("#lensN").textContent = fmt(n); $("#lensBar").innerHTML = top.map(i => `<i style="flex:${cnt[i]};background:rgb(${labs[i].rgb.join(",")})" title="${CH.esc(labs[i].name)}"></i>`).join("") + `<i style="flex:${Math.max(0, n - top.reduce((s, i) => s + cnt[i], 0))};background:#2a313b"></i>`;
  atlasLegend(cnt, labs); }
function atlasLegend(cnt, labs) { const box = $("#legend"); box.innerHTML = `<div class="lg-h"><span>${labs.length} ${CH.esc(ATL.lv[S.atlasPaint || 0].label.toLowerCase())} groups, counts on screen</span></div>`; const list = el("div", "lg-l");
  [...labs.keys()].filter(i => cnt[i] > 0).sort((a, b) => (S.atlasPaint || 0) ? cnt[b] - cnt[a] : a - b).forEach(i => list.append(el("div", "lg-r", `<i style="background:rgb(${labs[i].rgb.join(",")})"></i><span class="nm">${CH.esc(labs[i].name)}</span><span class="ct mono">${fmt(cnt[i])}</span>`))); box.append(list); }
function sectionTitle() { return `${M.short}${M.z_mm != null ? ` · z ${M.z_mm.toFixed(1)} mm` : ""} · ${fmt(N)} cells · ${M.genes.length} genes`; }
async function setMode(m) {
  if (m === "atlas" && !M.overview) m = "section";
  S.mode = m; document.body.dataset.mode = m; $$("#modeSw button").forEach(b => b.classList.toggle("on", b.dataset.m === m));
  const hec = $("#heT"), heb = $("#heBtn"); if (hec) hec.style.display = m === "atlas" ? "none" : ""; if (heb) heb.style.display = m === "atlas" ? "none" : "";
  if (m === "atlas") { await loadAtlas(); const settle = fin => { atlasView.resize(); if (!S.atlasFit) { atlasView.fit(ATL.bounds, 0.03, false); if (fin) S.atlasFit = 1; } lensAtlas(); drawAtlasOverlay(); }; setTimeout(() => settle(false), 30); setTimeout(() => settle(true), 450); $("#paneTitle").textContent = `${M.overview.label || "Overview"} · ${ATL.sections.length} ${M.noun}s · ${fmt(ATL.n)} cells`; atlasPanel(); }
  else { $("#paneTitle").textContent = sectionTitle(); showTool(S.tool || "selection"); setTimeout(() => { tissue.resize(); if (umap) umap.resize(); tissue.fit(M.tb, 0.04, true); legend(); lens(); }, 30); }
}

function atlasPanel() {
  const OV = M.overview, hasZ = ATL.sections.every(s => s.z != null);
  const mx = Math.max(...ATL.sections.map(s => s.n)); const w = 356, rh = 6, h = ATL.sections.length * rh + 30;
  let b = `<text x="8" y="14" fill="#9aa7b2" font-size="10">cells per ${CH.esc(M.noun)}${hasZ ? ", ordered by anterior-posterior position (z)" : ""}</text>`;
  ATL.sections.forEach((s, i) => { const y = 22 + i * rh, foc = isFocus(s); b += `<rect class="asec" data-l="${CH.esc(String(s.label))}" x="60" y="${y}" width="${(s.n / mx * (w - 120)).toFixed(1)}" height="${rh - 1.2}" rx="1.5" fill="${foc ? "#5ED3C6" : "#3b4652"}"><title>${CH.esc(M.noun)} ${CH.esc(secShort(s))}: ${fmt(s.n)} cells${s.z != null ? `, z ${s.z} mm` : ""}</title></rect>`; if (i % 6 === 0 || foc) b += `<text x="54" y="${y + 5}" text-anchor="end" fill="${foc ? "#5ED3C6" : "#7d8a96"}" font-size="8.5" font-family="JetBrains Mono, monospace">${hasZ ? s.z.toFixed(1) : CH.esc(secShort(s))}</text>`; });
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="Inter, Arial, sans-serif"><rect width="${w}" height="${h}" fill="#0b0e13"/>${b}</svg>`;
  const f = focusSec();
  panel(`${OV.label || "Overview"}`, OV.desc || "",
    `<div class="kpis"><div><b class="mono">${(ATL.n / 1e6).toFixed(2)}M</b><span>cells drawn</span></div><div><b class="mono">${ATL.sections.length}</b><span>${CH.esc(M.noun)}s</span></div><div><b class="mono">${ATL.lv[0].items.length}</b><span>${CH.esc(ATL.lv[0].label.toLowerCase())} groups</span></div><div><b class="mono">1</b><span>WebGL draw call</span></div></div>`
    + `<div class="answer">All ${fmt(ATL.n)} cells from ${CH.esc(ATL.source || DS.name)} are on the GPU at once. Zoom anywhere: the on-screen count above updates as you move.${f ? ` Click ${CH.esc(M.noun)} <b>${CH.esc(secShort(f))}</b> to open the full workbench with all ${M.genes.length} genes.` : ""}</div>`
    + svgBlock("figAtl", svg, `${CH.esc(M.noun[0].toUpperCase() + M.noun.slice(1))} sizes`) + (OV.meth ? `<div class="meth mut">${CH.esc(OV.meth)}</div>` : ""));
  wireFigs(); $$("#figAtl .asec").forEach(r => r.onclick = () => { const s = ATL.sections.find(x => x.label === r.dataset.l); const b = [ATL.bounds[0] + s.gx - 0.2, ATL.bounds[0] + s.gx + ATL.grid.W - 0.6, ATL.bounds[2] + s.gy - 0.2, ATL.bounds[2] + s.gy + ATL.grid.H - 0.6]; atlasView.fit(b, 0.04); });
}

/* ---------- export ---------- */
function dl(blob, name) { const a = document.createElement("a"); a.href = URL.createObjectURL(blob); a.download = name; document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500); }
function dlSvg(svg, name) { const s = new XMLSerializer().serializeToString(svg); dl(new Blob([s], { type: "image/svg+xml" }), `artemis_${name}.svg`); note("export", `plt.savefig("artemis_${name}.svg")  # editable vector`, "editable vector figure"); }
function svgToPng(svg, name) { const s = new XMLSerializer().serializeToString(svg); const img = new Image(); const w = +svg.getAttribute("width"), h = +svg.getAttribute("height");
  img.onload = () => { const c = document.createElement("canvas"); c.width = w * 3; c.height = h * 3; const g = c.getContext("2d"); g.scale(3, 3); g.drawImage(img, 0, 0); c.toBlob(b => dl(b, `artemis_${name}.png`)); }; img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(s); }
function legendItems() { const p = S.paint; if (S.mode === "atlas") { const labs = ATL.lv[S.atlasPaint || 0].items; return { cat: labs.slice(0, 40).map(l => [l.name, l.rgb]) }; }
  if (p.kind === "cat") { const labs = M.labels[p.level], li = LI[p.level], cnt = new Uint32Array(labs.length), hid = S.hidden[p.level] || {}; for (let i = 0; i < N; i++) { const l = LAB[LL * i + li]; if (l < cnt.length) cnt[l]++; }
    return { cat: [...cnt.keys()].filter(i => cnt[i] && !hid[i]).sort((a, b) => cnt[b] - cnt[a]).slice(0, 24).map(i => [labs[i].name, labs[i].rgb]) }; }
  if (p.kind === "gene") return { ramp: M.genes[p.g], max: (p.top / M.expr_scale).toFixed(1) }; return { two: [M.genes[p.g], M.genes[p.g2]] }; }
function figureTitle() { return S.mode === "atlas" ? `${DS.name}, ${ATL.sections.length} ${M.noun}s` : `${DS.name} · ${M.short} · ${S.paint.kind === "cat" ? LEVELS[S.paint.level] : S.paint.kind === "gene" ? M.genes[S.paint.g] : M.genes[S.paint.g] + " + " + M.genes[S.paint.g2]}`; }
function exportPNG() {
  const views = S.mode === "atlas" ? [atlasView] : [tissue, umap].filter(Boolean); const k = 3, pad = 24 * k, legW = 250 * k;
  const shots = views.map(v => { const old = v.dpr; v.dpr = k; v.c.width = Math.round(v.w * k); v.c.height = Math.round(v.h * k); v.draw(); const c = document.createElement("canvas"); c.width = v.c.width; c.height = v.c.height; c.getContext("2d").drawImage(v.c, 0, 0); v.dpr = old; v.resize(); v.draw(); return { c, v }; });
  const W = shots.reduce((s, x) => s + x.c.width, 0) + pad * (shots.length + 1) + legW, H = Math.max(...shots.map(x => x.c.height)) + pad * 2 + 60 * k; const top = pad + 34 * k;
  const out = document.createElement("canvas"); out.width = W; out.height = H; const g = out.getContext("2d"); g.fillStyle = "#07080b"; g.fillRect(0, 0, W, H);
  g.fillStyle = "#e6edf0"; g.font = `600 ${16 * k}px Inter, sans-serif`; g.fillText(figureTitle(), pad, pad + 6 * k); let x = pad;
  shots.forEach(({ c, v }, i) => { g.drawImage(c, x, top); const ov = v === tissue ? $("#ovT") : v === umap ? $("#ovU") : $("#ovA"); try { g.drawImage(ov, x, top, c.width, c.height); } catch (e) {} if (v === tissue || v === atlasView) { const target = 110 / v.cam.s; const steps = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10]; let L = steps[0]; for (const s of steps) if (s <= target) L = s; const px = L * v.cam.s * k;
    g.fillStyle = "#fff"; g.fillRect(x + 20 * k, top + c.height - 26 * k, px, 3 * k); g.font = `${11 * k}px Inter, sans-serif`; g.fillText(L < 1 ? Math.round(L * 1000) + " µm" : L + " mm", x + 20 * k, top + c.height - 32 * k); }
    g.fillStyle = "#9aa7b2"; g.font = `${11 * k}px Inter, sans-serif`; g.fillText(v === umap ? "UMAP" : v === atlasView ? "Atlas" : "Tissue", x, top - 8 * k); x += c.width + pad; });
  const L = legendItems(); let y = top + 12 * k; g.font = `${11 * k}px Inter, sans-serif`;
  if (L.cat) L.cat.forEach(([n, rgb]) => { g.fillStyle = `rgb(${rgb.join(",")})`; g.beginPath(); g.arc(x + 6 * k, y - 4 * k, 5 * k, 0, 7); g.fill(); g.fillStyle = "#d9e2e8"; g.fillText(n.slice(0, 30), x + 16 * k, y); y += 16 * k; });
  if (L.ramp) { for (let i = 0; i < 200; i++) { g.fillStyle = `rgb(${rampAt(i / 199).join(",")})`; g.fillRect(x + i * k, y, k + 1, 10 * k); } g.fillStyle = "#d9e2e8"; g.fillText(`${L.ramp} log2 expression, 0 to ${L.max}`, x, y + 26 * k); }
  if (L.two) { g.fillStyle = "#ff5a4a"; g.fillText(L.two[0] + " (red)", x, y); g.fillStyle = "#3ee6f0"; g.fillText(L.two[1] + " (cyan)", x, y + 16 * k); }
  g.fillStyle = "#6f7c88"; g.font = `${9.5 * k}px Inter, sans-serif`; g.fillText(`Data: ${(M.citation && M.citation.text) || M.source || ""}. Figure: Artemis Spatial Workbench.`, pad, H - 12 * k);
  out.toBlob(b => dl(b, `artemis_view_${S.mode}.png`)); note("export", `plt.savefig("artemis_view_${S.mode}.png", dpi=300)`, `${W} x ${H} px`);
}
function exportSVG() {
  const views = (S.mode === "atlas" ? [[atlasView, null]] : [[tissue, XY], [umap, UM]]).filter(v => v[0]); const parts = []; let X0 = 20; const T = 40; let maxH = 0; let total = 0;
  const lutRGB = i => { const b = (S.mode === "atlas" ? null : CUR.lut); return b && b[i * 4] != null ? [b[i * 4], b[i * 4 + 1], b[i * 4 + 2]] : [128, 128, 128]; };
  for (const [v, P] of views) { const w = Math.round(v.w), h = Math.round(v.h); maxH = Math.max(maxH, h); const [x0, x1, y0, y1] = v.viewBounds(); const groups = new Map(); const r = Math.max(0.4, (v.active.size || v.o.size) * v.cam.s / 2);
    const n = S.mode === "atlas" ? ATL.n : N; const getX = S.mode === "atlas" ? ATL.X : i => P[2 * i], getY = S.mode === "atlas" ? ATL.Y : i => P[2 * i + 1];
    let inView = 0; for (let i = 0; i < n; i++) { const x = getX(i), y = getY(i); if (x >= x0 && x <= x1 && y >= y0 && y <= y1) inView++; } const keep = Math.min(1, 150000 / Math.max(1, inView));
    let seed = 7; const rnd = () => (seed = (seed * 1103515245 + 12345) >>> 0) / 4294967296;
    for (let i = 0; i < n; i++) { const x = getX(i), y = getY(i); if (x < x0 || x > x1 || y < y0 || y > y1) continue; if (S.mode !== "atlas" && (FLAGS[i] & 4)) continue; if (keep < 1 && rnd() > keep) continue;
      let rgb; if (S.mode === "atlas") { const labs = ATL.lv[S.atlasPaint || 0].items; const l = ATLF[6 * i + 4 + (S.atlasPaint || 0)]; rgb = labs[l] ? labs[l].rgb : [90, 90, 90]; } else { rgb = lutRGB(Math.max(0, Math.min(1023, Math.round(CUR.vals[i])))) || [90, 90, 90]; if ((S.selA || S.selB || S.hi) && !(FLAGS[i] & 11)) rgb = [52, 58, 66]; }
      const key = "#" + rgb.map(c => c.toString(16).padStart(2, "0")).join(""); const s = v.toScreen(x, y); if (!groups.has(key)) groups.set(key, []); groups.get(key).push(`<circle cx="${s[0].toFixed(1)}" cy="${s[1].toFixed(1)}" r="${r.toFixed(2)}"/>`); total++; }
    let g = `<g transform="translate(${X0} ${T})"><rect width="${w}" height="${h}" fill="#07080b"/><clipPath id="cp${X0}"><rect width="${w}" height="${h}"/></clipPath><g clip-path="url(#cp${X0})">`; for (const [k, arr] of groups) g += `<g fill="${k}">${arr.join("")}</g>`; g += `</g>`;
    const paneName = v === tissue ? "tissue" : v === umap ? "umap" : "atlas";
    for (const [P2, pn, col] of [[S.polyA, S.polyPane, "#5ED3C6"], [S.polyB, S.polyPaneB, "#FFB547"]]) if (P2 && pn === paneName) g += `<path d="${P2.map((q, i) => { const s2 = v.toScreen(q[0], q[1]); return (i ? "L" : "M") + s2[0].toFixed(1) + " " + s2[1].toFixed(1); }).join("")}Z" fill="none" stroke="${col}" stroke-width="2"/>`;
    if (v !== umap) { const target = 110 / v.cam.s; const steps = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10]; let L = steps[0]; for (const s of steps) if (s <= target) L = s; g += `<rect x="20" y="${h - 24}" width="${(L * v.cam.s).toFixed(1)}" height="3" fill="#fff"/><text x="20" y="${h - 30}" fill="#fff" font-size="11">${L < 1 ? Math.round(L * 1000) + " µm" : L + " mm"}</text>`; }
    g += `<text x="0" y="-8" fill="#9aa7b2" font-size="11">${v === umap ? "UMAP" : "Tissue"}</text></g>`; parts.push(g); X0 += w + 24; }
  const L = legendItems(); let lg = `<g transform="translate(${X0} ${T + 10})" font-size="11">`; let y = 0;
  if (L.cat) L.cat.forEach(([n, rgb]) => { lg += `<circle cx="6" cy="${y - 4}" r="5" fill="rgb(${rgb.join(",")})"/><text x="16" y="${y}" fill="#d9e2e8">${CH.esc(n)}</text>`; y += 16; });
  if (L.ramp) { lg += `<defs><linearGradient id="rmp">${[0, .2, .4, .6, .8, 1].map(t => `<stop offset="${t}" stop-color="rgb(${rampAt(t).join(",")})"/>`).join("")}</linearGradient></defs><rect width="200" height="10" fill="url(#rmp)"/><text y="26" fill="#d9e2e8"><tspan font-style="italic">${CH.esc(L.ramp)}</tspan> log2 expression, 0 to ${L.max}</text>`; }
  if (L.two) lg += `<text fill="#ff5a4a" font-style="italic">${CH.esc(L.two[0])} (red)</text><text y="16" fill="#3ee6f0" font-style="italic">${CH.esc(L.two[1])} (cyan)</text>`;
  lg += `</g>`; const W = X0 + 260, H = maxH + T + 40;
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Inter, Arial, sans-serif"><rect width="${W}" height="${H}" fill="#07080b"/><text x="20" y="22" fill="#e6edf0" font-size="15" font-weight="600">${CH.esc(figureTitle())}</text>${parts.join("")}${lg}<text x="20" y="${H - 12}" fill="#6f7c88" font-size="9.5">Data: ${CH.esc((M.citation && M.citation.text) || M.source || "")}. Figure: Artemis Spatial Workbench. Each cell is one editable circle, grouped by colour.</text></svg>`;
  dl(new Blob([svg], { type: "image/svg+xml" }), `artemis_view_${S.mode}.svg`); note("export", `plt.savefig("artemis_view_${S.mode}.svg")`, `${fmt(total)} editable circles`);
}

/* ---------- right tabs, keys, wiring ---------- */
function setRtab(t) { $$("#rtabs button").forEach(b => b.classList.toggle("on", b.dataset.r === t)); $("#res").classList.toggle("on", t === "res"); $("#nbw").classList.toggle("on", t === "nb"); const aw = $("#askw"); if (aw) aw.classList.toggle("on", t === "ask"); }
function wire() {
  $$("#ptabs button").forEach(b => b.onclick = () => { const t = b.dataset.t; setTab(t);
    if (S.mode === "atlas") { S.atlasPaint = t === "regions" && ATL.lv[1] ? 1 : 0; atlasView.paint(S.atlasPaint, lutCategorical(ATL.lv[S.atlasPaint].items.map(c => c.rgb))); lensAtlas(); return; }
    const optHtml = ls => ls.map(l => `<option value="${CH.esc(l.key)}">${CH.esc(l.label)} (${presentIds(l.key).length})</option>`).join("");
    if (t === "types") { if (!TLs.length) return; $("#levelSel").innerHTML = optHtml(TLs); S.paint = { kind: "cat", level: TLs[0].key }; applyPaint(); }
    if (t === "regions") { if (!RLs.length) return; $("#levelSel").innerHTML = optHtml(RLs); S.paint = { kind: "cat", level: RLs[0].key }; applyPaint(); }
    if (t === "gene") { const g = S.gene != null ? S.gene : defaultGene(); paintGene(g); } });
  $("#levelSel").onchange = () => { S.paint = { kind: "cat", level: $("#levelSel").value }; applyPaint(); };
  $$(".tool").forEach(b => b.onclick = () => { if (S.mode === "atlas") setMode("section"); showTool(b.dataset.tool); });
  $$("#rtabs button").forEach(b => b.onclick = () => setRtab(b.dataset.r));
  document.body.insertAdjacentHTML("beforeend", '<div id="lassoHud"></div>');
  const nbd = $("#nbDl"), nbc = $("#nbCopyAll");
  if (nbd) nbd.onclick = () => { dl(new Blob([nbPy()], { type: "text/x-python" }), "artemis_notebook.py"); note("export", `# notebook saved: artemis_notebook.py`, "full session as runnable Python"); };
  if (nbc) nbc.onclick = () => { navigator.clipboard.writeText(nbPy()); toast("Notebook copied as runnable Python"); };
  $("#nb").addEventListener("click", e => { const b = e.target.closest("[data-nbi]"); if (!b) return; navigator.clipboard.writeText(NBLOG[+b.dataset.nbi].code); b.textContent = "copied"; setTimeout(() => (b.textContent = "copy"), 1200); });
  $("#bLasso").onclick = () => setLasso(S.lasso === "A" ? null : "A"); $("#bLassoB").onclick = () => setLasso(S.lasso === "B" ? null : "B");
  $("#bClear").onclick = clearSel; $("#bFit").onclick = () => { if (S.mode === "atlas") atlasView.fit(ATL.bounds, 0.03); else { tissue.fit(M.tb, 0.04); if (umap) umap.fit(M.ub, 0.06); } };
  $("#bPNG").onclick = exportPNG; $("#bSVG").onclick = exportSVG;
  $("#bUmap").onclick = () => { if (!UM) return toast("This dataset carries no UMAP embedding."); document.body.classList.toggle("noumap"); setTimeout(() => { tissue.resize(); if (umap) umap.resize(); }, 320); };
  document.addEventListener("keydown", e => { if (e.target.matches("input,select,textarea") || e.metaKey || e.ctrlKey || e.altKey) return; const k = e.key.toLowerCase();
    if (k === "l") setLasso(S.lasso === "A" ? null : "A"); else if (k === "b") setLasso(S.lasso === "B" ? null : "B"); else if (k === "m") toggleMag(); else if (k === "escape") { if (S.mag) magOff(); else { setLasso(null); clearSel(); } } else if (k === "f") $("#bFit").click(); else if (k === "s" && e.shiftKey) exportPNG(); else if (k === "a") { if (M && M.overview) setMode(S.mode === "atlas" ? "section" : "atlas"); } });
  let fr = 0, t0 = performance.now(); const fps = t => { fr++; if (t - t0 > 1000) { $("#fps").textContent = Math.round(fr * 1000 / (t - t0)) + " fps"; fr = 0; t0 = t; } requestAnimationFrame(fps); }; requestAnimationFrame(fps);
}
async function start() {
  wire();
  try {
    REG = await (await fetch(DATA + "datasets.json")).json();
    const want = Q.get("ds"); DS = REG.datasets.find(d => d.slug === want) || REG.datasets.find(d => d.default) || REG.datasets[0];
    if (!DS) throw new Error("no dataset in data/datasets.json");
    await loadSection();
  } catch (e) { status("Could not start: " + e.message); console.error(e); return; }
  showTool("selection");
  setRtab("ask");
  if (Q.get("mode") === "atlas") setMode("atlas");
  if (Q.has("demo")) demo();
}
/* scripted demo for screenshots: ?demo=lasso|region|nhood|coexpr|gene */
async function demo() {
  const d = Q.get("demo"); const wait = ms => new Promise(r => setTimeout(r, ms)); while (!S.workerReady) await wait(200);
  if (d === "gene") { paintGene(defaultGene()); }
  if (d === "lasso" || d === "lassoB") { const ctr = [M.tb[0] + (M.tb[1] - M.tb[0]) * 0.5, M.tb[2] + (M.tb[3] - M.tb[2]) * 0.56]; const poly = []; for (let a = 0; a < 6.28; a += 0.2) poly.push([ctr[0] + 0.55 * Math.cos(a) * (1 + 0.15 * Math.sin(3 * a)), ctr[1] + 0.45 * Math.sin(a)]); finishLasso(poly, "tissue", "A");
    if (d === "lassoB") { await wait(800); const c2 = [M.tb[0] + (M.tb[1] - M.tb[0]) * 0.3, M.tb[2] + (M.tb[3] - M.tb[2]) * 0.18]; const p2 = []; for (let a = 0; a < 6.28; a += 0.2) p2.push([c2[0] + 0.5 * Math.cos(a), c2[1] + 0.3 * Math.sin(a)]); finishLasso(p2, "tissue", "B"); } }
  if (d === "region") { showTool("region"); await wait(200); $("#rgGo").click(); }
  if (d === "nhood") { showTool("nhood"); }
  if (d === "coexpr") { paintGene(defaultGene()); await wait(400); showTool("coexpr"); }
  if (d === "two") { paintGene(defaultGene()); await wait(300); showTool("coexpr"); await wait(200); const p = $("#res .pick"); if (p) p.dispatchEvent(new MouseEvent("click", { bubbles: true })); }
}
window.addEventListener("DOMContentLoaded", start);
window.SVWActions = {
  get M() { return M; }, get N() { return N; }, get S() { return S; }, get DS() { return DS; }, get REG() { return REG; },
  get LEVELS() { return LEVELS; }, get LI() { return LI; }, get LL() { return LL; }, get PL() { return PL; }, get TLs() { return TLs; }, get RLs() { return RLs; },
  get LAB() { return LAB; }, get CO_CELL() { return CO_CELL; }, get CO_SP() { return CO_SP; },
  fmt, call, note, toast, status, paintGene, paintTwo, showTool, setMode, setRtab, runCompare, defaultGene, svgBlock, wireFigs, geneValues, clearSel, describe, summaryLine,
  finishLasso, liveLasso, hideLassoHud, _views: () => ({ tissue, umap }),
  paintLevel(key) { if (!M.labels[key]) { toast(`No annotation level named "${CH.esc(String(key))}". Levels: ${M.levels.map(l => l.key).join(", ")}`); return; } const isR = RLs.some(l => l.key === key); setTab(isR ? "regions" : "types"); const ls = isR ? RLs : TLs; $("#levelSel").innerHTML = ls.map(l => `<option value="${CH.esc(l.key)}">${CH.esc(l.label)}</option>`).join(""); $("#levelSel").value = key; S.paint = { kind: "cat", level: key }; applyPaint(); },
  counts(key) { const li = LI[key], labs = M.labels[key], cnt = new Uint32Array(labs.length); for (let i = 0; i < N; i++) { const l = LAB[LL * i + li]; if (l < labs.length) cnt[l]++; } return labs.map((l, i) => ({ id: i, name: l.name, n: cnt[i], rgb: l.rgb })); },
  maskForLabel(key, id) { const li = LI[key]; const m = new Uint8Array(N); let n = 0; for (let i = 0; i < N; i++) if (LAB[LL * i + li] === id) { m[i] = 1; n++; } return { mask: m, n }; },
  setSelection(which, mask) { if (which === "B") { S.selB = mask; S.polyB = null; S.polyPaneB = null; } else { S.selA = mask; S.polyA = null; S.polyPane = null; } updateFlags(); drawOverlay("tissue"); drawOverlay("umap"); },
  loadMemoryDataset(o) { /* drag-drop path: everything stays in this browser */
    DS = { slug: "dropped", dir: null, manifest: null, name: o.manifest.name, short: o.manifest.short || o.manifest.name, tab_title: `Artemis Spatial Workbench · ${o.manifest.name}` };
    applyManifest(o.manifest); M.expr_chunks = null;
    bootData({ xy: o.xy, um: o.um || null, lab: o.lab, knn: o.knn || null, cc: null, cs: null },
      { type: "init-mem", meta: { n: M.n, genes: M.genes, expr_scale: M.expr_scale, levels: M.levels, labels: M.labels, K: M.K }, expr: o.expr.buffer, labels: o.lab.buffer.slice(0), knn: o.knn ? o.knn.buffer.slice(0) : null },
      [o.expr.buffer]);
    showTool("selection"); setRtab("ask");
  },
};
window.SVWApp = { S, setMode, atlasScreen: l => { const s = ATL.sections.find(x => x.label.endsWith(l)); const r = $("#cvA").getBoundingClientRect(); const p = atlasView.toScreen(ATL.bounds[0] + s.gx + 5, ATL.bounds[2] + s.gy + 4); return [r.left + p[0], r.top + p[1]]; }, exportPNG, exportSVG, paintGene, showTool };
})();
