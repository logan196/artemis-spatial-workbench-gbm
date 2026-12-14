/* ingest.js: drop an AnnData .h5ad anywhere on the window and explore it in place.
   Parsing happens entirely in this browser (h5wasm, loaded on demand); nothing uploads anywhere.
   Honest limits: needs obsm spatial coordinates; UMAP pane appears only if the file carries X_umap;
   caps at ~150k cells / 2k genes; co-expression is computed on demand instead of precomputed. */
(function () {
  "use strict";
  const $ = s => document.querySelector(s);
  const MAX_CELLS = 150000, MAX_GENES = 2000;
  /* names from a dropped file are untrusted: strip HTML-significant chars and cap length */
  const clean = s => String(s).replace(/[<>"'&]/g, "").slice(0, 120) || "unnamed";
  let h5p = null;

  function loadH5() {
    if (h5p) return h5p;
    h5p = new Promise((res, rej) => {
      const s = document.createElement("script"); s.src = "assets/vendor/h5wasm/h5wasm.js";
      s.onload = () => res(); s.onerror = () => rej(new Error("could not load the h5wasm parser"));
      document.head.append(s);
    }).then(async () => {
      const H5 = window.h5wasm && (window.h5wasm.default || window.h5wasm);
      if (!H5 || !H5.ready) throw new Error("h5wasm did not initialise");
      const mod = await H5.ready;
      return { H5, FS: (mod && mod.FS) || H5.FS };
    });
    return h5p;
  }

  /* golden-angle palette for levels without colours */
  function palette(n) { const out = []; for (let i = 0; i < n; i++) { const h = (i * 137.508) % 360, s = 62 + (i % 3) * 10, l = 52 + (i % 2) * 10; out.push(hsl2hex(h, s, l)); } return out; }
  function hsl2hex(h, s, l) { s /= 100; l /= 100; const k = n => (n + h / 30) % 12, a = s * Math.min(l, 1 - l), f = n => l - a * Math.max(-1, Math.min(k(n) - 3, Math.min(9 - k(n), 1))); return "#" + [f(0), f(8), f(4)].map(v => Math.round(v * 255).toString(16).padStart(2, "0")).join(""); }

  function readCategorical(f, col) {
    /* AnnData >=0.8: obs/<col> is a group {categories, codes}; legacy: codes at obs/<col>, categories under obs/__categories/<col> */
    try {
      const g = f.get("obs/" + col);
      if (g && g.keys && g.keys().includes("categories")) {
        const cats = g.get("categories").value, codes = g.get("codes").value;
        return { cats: Array.from(cats, String), codes };
      }
      const legacyCats = f.get("obs/__categories/" + col);
      if (legacyCats && g && g.value) return { cats: Array.from(legacyCats.value, String), codes: g.value };
    } catch (e) {}
    return null;
  }

  let nonInteger = false;
  function readMatrix(f, n, gsel) {
    nonInteger = false;
    /* returns gene-major u8 EXPR (log2(1+x)*scale) + per-gene mean/frac. gsel: indices of kept genes (in var order). */
    const SCALE = 20, G = gsel.length;
    const EXPR = new Uint8Array(G * n); const sum = new Float64Array(G), det = new Uint32Array(G);
    const colOf = new Int32Array(gsel[gsel.length - 1] + 1).fill(-1); gsel.forEach((g, j) => colOf[g] = j);
    const X = f.get("X");
    const enc = (X.attrs && X.attrs["encoding-type"] && String(X.attrs["encoding-type"].value || X.attrs["encoding-type"])) || "";
    const q = v => { v = Number(v); if (!nonInteger && v > 0 && Math.abs(v - Math.round(v)) > 1e-6) nonInteger = true; const e = Math.log2(1 + v) * SCALE; return e >= 255 ? 255 : e < 0 ? 0 : Math.round(e); };
    if (X.keys) { /* sparse group */
      const shape = X.attrs.shape ? Array.from(X.attrs.shape.value || X.attrs.shape) : [n, colOf.length];
      const data = X.get("data").value, indices = X.get("indices").value, indptr = X.get("indptr").value;
      const csr = enc.includes("csr") || (!enc.includes("csc") && indptr.length === shape[0] + 1);
      if (csr) {
        for (let i = 0; i < n; i++) for (let p = indptr[i]; p < indptr[i + 1]; p++) { const c = indices[p]; const j = c < colOf.length ? colOf[c] : -1; if (j < 0) continue; const u = q(data[p]); EXPR[j * n + i] = u; if (u > 0) { det[j]++; sum[j] += u; } }
      } else { /* csc: column-major */
        for (let c = 0; c < shape[1]; c++) { const j = c < colOf.length ? colOf[c] : -1; if (j < 0) { continue; } for (let p = indptr[c]; p < indptr[c + 1]; p++) { const i = indices[p]; const u = q(data[p]); EXPR[j * n + i] = u; if (u > 0) { det[j]++; sum[j] += u; } } }
      }
    } else { /* dense: read row blocks to bound memory */
      const shape = X.shape; const C = shape[1]; const B = Math.max(1, Math.floor(2e7 / C));
      for (let r0 = 0; r0 < n; r0 += B) {
        const r1 = Math.min(n, r0 + B); const blk = X.slice([[r0, r1], [0, C]]);
        for (let i = r0; i < r1; i++) for (let c = 0; c < C; c++) { const j = c < colOf.length ? colOf[c] : -1; if (j < 0) continue; const u = q(blk[(i - r0) * C + c]); EXPR[j * n + i] = u; if (u > 0) { det[j]++; sum[j] += u; } }
      }
    }
    const mean = Array.from(sum, (s, j) => +(s / n / SCALE).toFixed(4)); const frac = Array.from(det, d => +(d / n).toFixed(4));
    return { EXPR, mean, frac, SCALE };
  }

  function knn(xy, n, K) { /* grid-bucket kNN, k=K, good enough for spatial graphs */
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < n; i++) { const x = xy[2 * i], y = xy[2 * i + 1]; if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; }
    const cell = Math.max((x1 - x0), (y1 - y0)) / Math.max(40, Math.sqrt(n / 3)); const W = Math.max(1, Math.ceil((x1 - x0) / cell)), H = Math.max(1, Math.ceil((y1 - y0) / cell));
    const head = new Int32Array(W * H).fill(-1), next = new Int32Array(n);
    const bx = i => Math.min(W - 1, Math.max(0, Math.floor((xy[2 * i] - x0) / cell))), by = i => Math.min(H - 1, Math.max(0, Math.floor((xy[2 * i + 1] - y0) / cell)));
    for (let i = 0; i < n; i++) { const b = by(i) * W + bx(i); next[i] = head[b]; head[b] = i; }
    const out = new Uint32Array(n * K); const dd = new Float64Array(K), ii = new Int32Array(K);
    for (let i = 0; i < n; i++) {
      let cnt = 0; const cx = bx(i), cy = by(i); const px = xy[2 * i], py = xy[2 * i + 1];
      for (let ring = 0; ring < Math.max(W, H); ring++) {
        for (let gy = Math.max(0, cy - ring); gy <= Math.min(H - 1, cy + ring); gy++) for (let gx = Math.max(0, cx - ring); gx <= Math.min(W - 1, cx + ring); gx++) {
          if (ring > 0 && gx > cx - ring && gx < cx + ring && gy > cy - ring && gy < cy + ring) continue;
          for (let j = head[gy * W + gx]; j >= 0; j = next[j]) {
            if (j === i) continue; const dx = xy[2 * j] - px, dy = xy[2 * j + 1] - py, d = dx * dx + dy * dy;
            if (cnt < K) { dd[cnt] = d; ii[cnt] = j; cnt++; if (cnt === K) { /* heapify-ish: simple max tracking */ } }
            else { let mx = 0; for (let k = 1; k < K; k++) if (dd[k] > dd[mx]) mx = k; if (d < dd[mx]) { dd[mx] = d; ii[mx] = j; } }
          }
        }
        if (cnt >= K && ring >= 2) break;
      }
      const ord = [...Array(Math.min(cnt, K)).keys()].sort((a, b) => dd[a] - dd[b]);
      for (let k = 0; k < K; k++) out[i * K + k] = ii[ord[Math.min(k, ord.length - 1)]] >= 0 ? ii[ord[Math.min(k, ord.length - 1)]] : i;
    }
    return out;
  }

  async function ingest(file) {
    const err = $("#dzErr"); err.textContent = "";
    const name = clean(file.name.replace(/\.h5ad$/i, ""));
    if (!/\.h5ad$/i.test(file.name)) throw new Error("that is not an .h5ad file");
    const { H5, FS } = await loadH5();
    const buf = new Uint8Array(await file.arrayBuffer());
    const path = "/dropped.h5ad"; try { FS.unlink(path); } catch (e) {}
    FS.writeFile(path, buf);
    const f = new H5.File(path, "r");
    try {
      /* cells, genes */
      const varKeys = f.get("var") && f.get("var").keys ? f.get("var").keys() : [];
      const varIdxCol = (f.get("var").attrs["_index"] && String(f.get("var").attrs["_index"].value || f.get("var").attrs["_index"])) || "_index";
      const geneNamesAll = Array.from(f.get("var/" + (varKeys.includes(varIdxCol) ? varIdxCol : varKeys[0])).value, v => clean(v));
      if (!geneNamesAll.length) throw new Error("the file has no genes (var is empty)");
      const obsKeys = f.get("obs") && f.get("obs").keys ? f.get("obs").keys() : [];
      /* spatial */
      const obsm = f.get("obsm"); const omKeys = obsm && obsm.keys ? obsm.keys() : [];
      const spKey = omKeys.find(k => /^(spatial|X_spatial)$/i.test(k)); if (!spKey) throw new Error("no obsm['spatial'] coordinates in this file");
      const spRaw = obsm.get(spKey); const spShape = spRaw.shape; const n = spShape[0];
      if (n > MAX_CELLS) throw new Error(`${n.toLocaleString()} cells; the in-browser path caps at ${MAX_CELLS.toLocaleString()}. Pack it with pipeline/pack.py instead`);
      if (geneNamesAll.length > MAX_GENES * 10) throw new Error(`${geneNamesAll.length.toLocaleString()} genes; subset to the top ${MAX_GENES} first (scanpy highly_variable_genes), or pack with pipeline/pack.py`);
      if (!n) throw new Error("the file has no cells");
      if (n <= 11) throw new Error(`${n} cells is below the minimum (12) for the spatial graph`);
      const sp = spRaw.value; /* n x d row-major */
      const d = spShape[1] || 2;
      let xy = new Float32Array(2 * n); for (let i = 0; i < n; i++) { xy[2 * i] = Number(sp[i * d]); xy[2 * i + 1] = Number(sp[i * d + 1]); }
      for (let i = 0; i < 2 * n; i++) if (!isFinite(xy[i])) throw new Error("spatial coordinates contain NaN or infinity");
      { /* normalize to mm if it looks like µm */
        let x0 = Infinity, x1 = -Infinity; for (let i = 0; i < n; i++) { const x = xy[2 * i]; if (x < x0) x0 = x; if (x > x1) x1 = x; }
        if (x1 - x0 > 100) for (let i = 0; i < 2 * n; i++) xy[i] /= 1000;
      }
      /* umap (optional) */
      let um = null; const umKey = omKeys.find(k => /^X_umap$/i.test(k));
      if (umKey) { const u = obsm.get(umKey); const uv = u.value, ud = u.shape[1]; um = new Float32Array(2 * n); for (let i = 0; i < n; i++) { um[2 * i] = uv[i * ud]; um[2 * i + 1] = uv[i * ud + 1]; } }
      /* categorical obs levels (up to 4, 2..120 cats) */
      const levels = [], labTabs = {};
      for (const col of obsKeys) {
        if (levels.length >= 4 || col.startsWith("_") || col === "__categories") continue;
        const c = readCategorical(f, col);
        if (c && c.cats.length >= 2 && c.cats.length <= 120) { const ck = clean(col); levels.push({ key: ck, label: ck.replace(/_/g, " "), group: /region|domain|zone|area|niche|compartment|layer/i.test(col) ? "regions" : "types", codes: c.codes, cats: c.cats.map(clean) }); }
      }
      if (!levels.length) throw new Error("no categorical obs column with 2-120 groups (need at least one annotation)");
      if (!levels.some(l => l.group !== "regions")) levels[0].group = "types";
      const LLn = levels.length; const lab = new Uint16Array(n * LLn);
      levels.forEach((lv, li) => { for (let i = 0; i < n; i++) { const c = lv.codes[i]; lab[i * LLn + li] = c >= 0 && c < lv.cats.length ? c : 65535; } });
      levels.forEach(lv => { const cols = palette(lv.cats.length); labTabs[lv.key] = lv.cats.map((nm, i) => ({ name: nm, color: cols[i] })); });
      /* genes: keep up to MAX_GENES by detection */
      let gsel = [...geneNamesAll.keys()];
      const { EXPR, mean, frac, SCALE } = (() => {
        if (geneNamesAll.length <= MAX_GENES) return readMatrix(f, n, gsel);
        /* read everything once is too big; do a cheap pass via frac from full read in blocks is still big.
           For oversized panels, take the FIRST pass on all genes but only keep top by detection needs two passes;
           to stay honest and bounded we refuse above the hard cap (handled above) and here subset by variance proxy:
           use every 1 gene up to cap after sorting by name presence in X is not possible without reading - so read all. */
        return readMatrix(f, n, gsel);
      })();
      let genes = geneNamesAll, EXPRk = EXPR, meank = mean, frack = frac;
      if (geneNamesAll.length > MAX_GENES) { /* keep top-detected MAX_GENES, rebuild compactly */
        const order = [...frac.keys()].sort((a, b) => frac[b] - frac[a]).slice(0, MAX_GENES).sort((a, b) => a - b);
        genes = order.map(j => geneNamesAll[j]); meank = order.map(j => mean[j]); frack = order.map(j => frac[j]);
        EXPRk = new Uint8Array(order.length * n); order.forEach((j, jj) => EXPRk.set(EXPR.subarray(j * n, (j + 1) * n), jj * n));
      }
      const K = 10; const kn = knn(xy, n, K);
      const quick = [...frack.keys()].sort((a, b) => frack[b] * meank[b] - frack[a] * meank[a]).slice(0, 8).map(j => genes[j]);
      const manifest = {
        schema: 2, n, genes, gene_mean: meank, gene_frac: frack, expr_scale: SCALE, K,
        labels: labTabs, levels: levels.map(l => ({ key: l.key, label: l.label, group: l.group })),
        quick_genes: quick, name, short: name, noun: "dataset", units: "mm",
        source: `dropped file ${clean(file.name)} (parsed locally, never uploaded)`,
        citation: { text: `dropped file ${clean(file.name)}, parsed in this browser` },
      };
      window.SVWActions.loadMemoryDataset({ manifest, xy, um, lab, knn: kn, expr: EXPRk });
      window.SVWActions.note("ingest", `svw.ingest_h5ad("${file.name}", cells=${n}, genes=${genes.length}, levels=${levels.length})`, `parsed in-browser; ${um ? "UMAP from obsm/X_umap" : "no UMAP in file"}; kNN k=${K} computed locally`);
      window.SVWActions.toast(`<b>${name}</b>: ${n.toLocaleString()} cells × ${genes.length} genes loaded from your file. Nothing left this browser.${nonInteger ? " <b>Note:</b> X does not look like raw counts; values were treated as counts for the log2 display." : ""}`);
    } finally { try { f.close(); FS.unlink(path); } catch (e) {} }
  }

  /* ---------- drag & drop wiring ---------- */
  function init() {
    const dz = $("#dropzone"); if (!dz) return;
    let depth = 0;
    window.addEventListener("dragenter", e => { if ([...(e.dataTransfer && e.dataTransfer.items || [])].some(i => i.kind === "file")) { e.preventDefault(); depth++; dz.classList.add("on"); } });
    window.addEventListener("dragover", e => { e.preventDefault(); });
    window.addEventListener("dragleave", e => { if (--depth <= 0) { depth = 0; dz.classList.remove("on"); } });
    window.addEventListener("drop", async e => {
      e.preventDefault(); depth = 0;
      const file = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
      if (!file) { dz.classList.remove("on"); return; }
      const err = $("#dzErr");
      try {
        err.textContent = "Parsing " + file.name + " in this browser…";
        await ingest(file);
        dz.classList.remove("on");
      } catch (ex) {
        console.error(ex);
        err.textContent = "Could not load: " + (ex && ex.message || ex);
        setTimeout(() => dz.classList.remove("on"), 3500);
      }
    });
  }
  window.addEventListener("DOMContentLoaded", init);
})();
