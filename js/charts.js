/* Publication-panel SVG chart builders. Every chart is a self-contained journal-style
   figure: white panel, title band, test + n subtitle, data-source footer — so the SVG
   that renders in the chat or a tool panel is, unchanged, the figure you can put in a
   deck or a manuscript. Interaction hooks (data-g/data-a/data-c, .pick/.crow) are kept. */
"use strict";
(function () {
const NS = "http://www.w3.org/2000/svg";
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const F = "font-family='Inter, Arial, sans-serif'";
const MONO = "font-family='JetBrains Mono, Menlo, monospace'";
/* paper palette */
const INK = "#1a202c", INK2 = "#334155", MUT = "#64748b", FAINT = "#94a3b8",
      GRID = "#eef1f5", AXIS = "#cbd5e1", UP = "#0d9488", DN = "#d97706", NSC = "#9ca3af";
const ctx = { source: "" }; /* set from the manifest at load; baked into every footer */
function fmtN(n) { return (+n).toLocaleString("en-US"); }
function trunc(s, n) { s = String(s); return s.length > n ? s.slice(0, n - 1) + "…" : s; }

function wrap(w, innerH, body, title, sub) {
  const hdr = title ? (sub ? 40 : 26) : 0;
  const src = ctx.source ? trunc(`Data: ${ctx.source}`, Math.floor((w - 150) / 4.1)) : "";
  const foot = 15;
  const h = hdr + innerH + foot;
  let head = "";
  if (title) head += `<text x="10" y="17" fill="${INK}" font-size="12" font-weight="700">${esc(title)}</text>`;
  if (title && sub) head += `<text x="10" y="31" fill="${MUT}" font-size="9.5">${esc(trunc(sub, Math.floor((w - 16) / 4.8)))}</text>`;
  if (title) head += `<line x1="0" y1="${hdr - 1}" x2="${w}" y2="${hdr - 1}" stroke="${GRID}"/>`;
  const footer = `<text x="10" y="${h - 4.5}" fill="${FAINT}" font-size="8">${esc(src)}</text>`
    + `<text x="${w - 8}" y="${h - 4.5}" text-anchor="end" fill="${FAINT}" font-size="8">Artemis Spatial Workbench</text>`;
  return `<svg xmlns="${NS}" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" ${F} font-size="11">${title ? `<title>${esc(title)}</title>` : ""}<rect width="${w}" height="${h}" fill="#ffffff"/>${head}<g transform="translate(0 ${hdr})">${body}</g>${footer}</svg>`;
}
function fmtP(lq) { if (lq <= -300) return "1e" + Math.round(lq); const p = Math.pow(10, lq); return p < 1e-3 ? p.toExponential(1) : p.toFixed(3); }

/* composition: share in A vs share in B/rest, paired bars, enrichment ratio + q */
function composition(rows, opts) {
  const w = opts.w || 360, rh = 22, n = rows.length, innerH = 8 + n * rh + 18, lab = 150, bw = w - lab - 70;
  const mx = Math.max(...rows.map(r => Math.max(r.shareA, r.shareB)), 1e-6);
  let b = "";
  rows.forEach((r, i) => { const y = 8 + i * rh; const wa = r.shareA / mx * bw, wb = r.shareB / mx * bw; const sig = r.lq < Math.log10(0.05);
    b += `<g data-c="${r.c}" class="crow"><text x="${lab - 6}" y="${y + 14}" text-anchor="end" fill="${INK2}" font-size="10.5">${esc(trunc(r.name, 24))}</text>`
      + `<rect x="${lab}" y="${y + 4}" width="${Math.max(1, wa).toFixed(1)}" height="8" rx="2" fill="${r.color}"/>`
      + `<rect x="${lab}" y="${y + 13}" width="${Math.max(1, wb).toFixed(1)}" height="5" rx="2" fill="none" stroke="${r.color}" stroke-width="1" opacity=".75"/>`
      + `<text x="${w - 8}" y="${y + 14}" text-anchor="end" fill="${sig ? (r.ratio > 1 ? UP : DN) : FAINT}" ${MONO} font-size="10">${r.ratio >= 10 ? r.ratio.toFixed(0) : r.ratio.toFixed(2)}x${sig ? " *" : ""}</text></g>`; });
  b += `<text x="10" y="${innerH - 4}" fill="${FAINT}" font-size="8.5">ratio = observed / expected count; * exact hypergeometric test, BH q &lt; 0.05</text>`;
  return wrap(w, innerH, b, opts.title || "Cell-type composition",
    opts.sub || `${trunc(opts.aLabel, 18)} (filled) vs ${trunc(opts.bLabel, 18)} (outline)`);
}

/* volcano: log2FC vs -log10 q, top genes labelled */
function volcano(genes, opts) {
  const w = opts.w || 360, innerH = opts.h || 240, L = 44, R = 12, T = 10, B = 34;
  const xs = genes.map(g => g.lfc), ys = genes.map(g => (-g.lq));
  const xm = Math.max(0.5, ...xs.map(Math.abs)) * 1.08, ym = Math.max(2, ...ys) * 1.08;
  const X = v => L + (v + xm) / (2 * xm) * (w - L - R), Y = v => innerH - B - v / ym * (innerH - T - B);
  const sigq = Math.log10(0.05);
  const nSig = genes.filter(g => g.lq < sigq).length;
  let b = "";
  const ystep = ym > 3000 ? 1000 : ym > 1500 ? 500 : ym > 600 ? 200 : ym > 150 ? 100 : ym > 60 ? 20 : ym > 20 ? 10 : 2;
  for (let v = 0; v <= ym; v += ystep) { b += `<line x1="${L}" y1="${Y(v)}" x2="${w - R}" y2="${Y(v)}" stroke="${GRID}"/><text x="${L - 5}" y="${Y(v) + 3}" text-anchor="end" fill="${MUT}" font-size="9">${v}</text>`; }
  b += `<line x1="${L}" y1="${innerH - B}" x2="${w - R}" y2="${innerH - B}" stroke="${AXIS}"/><line x1="${L}" y1="${T}" x2="${L}" y2="${innerH - B}" stroke="${AXIS}"/>`;
  b += `<line x1="${X(0)}" y1="${T}" x2="${X(0)}" y2="${innerH - B}" stroke="${AXIS}" stroke-dasharray="3 3" opacity=".6"/><line x1="${L}" y1="${Y(-sigq)}" x2="${w - R}" y2="${Y(-sigq)}" stroke="${AXIS}" stroke-dasharray="3 3" opacity=".6"/>`;
  const step = xm > 4 ? 2 : xm > 2 ? 1 : 0.5;
  for (let v = -Math.floor(xm / step) * step; v <= xm; v += step) b += `<text x="${X(v).toFixed(1)}" y="${innerH - B + 13}" text-anchor="middle" fill="${MUT}" font-size="9">${+v.toFixed(1)}</text>`;
  b += `<text x="${(L + w - R) / 2}" y="${innerH - 6}" text-anchor="middle" fill="${INK2}" font-size="10">log2 fold change (${esc(trunc(opts.aLabel, 16))} vs ${esc(trunc(opts.bLabel, 16))})</text>`;
  b += `<text transform="translate(11 ${(T + innerH - B) / 2}) rotate(-90)" text-anchor="middle" fill="${INK2}" font-size="10">-log10 q (BH)</text>`;
  genes.forEach(g => { const up = g.lq < sigq && g.lfc > 0.1, dn = g.lq < sigq && g.lfc < -0.1; const c = up ? UP : dn ? DN : NSC;
    b += `<circle cx="${X(g.lfc).toFixed(1)}" cy="${Y((-g.lq)).toFixed(1)}" r="${up || dn ? 2.6 : 1.8}" fill="${c}" opacity="${up || dn ? 0.85 : 0.5}" data-g="${g.g}"><title>${esc(g.gene)} log2FC ${g.lfc.toFixed(2)} q ${fmtP(g.lq)}</title></circle>`; });
  const lab = [...genes].filter(g => g.lq < sigq).sort((a, c) => (Math.abs(c.lfc) * (-c.lq)) - (Math.abs(a.lfc) * (-a.lq))).slice(0, opts.nlab || 10);
  lab.forEach(g => { const x = X(g.lfc), y = Y((-g.lq)); b += `<text x="${(x + (g.lfc > 0 ? 4 : -4)).toFixed(1)}" y="${(y - 3).toFixed(1)}" text-anchor="${g.lfc > 0 ? "start" : "end"}" fill="${INK}" font-size="9.5" font-style="italic">${esc(g.gene)}</text>`; });
  const nTxt = opts.n1 ? ` · n ${fmtN(opts.n1)} vs ${fmtN(opts.n2)}` : "";
  return wrap(w, innerH, b, opts.title || "Differential expression",
    opts.sub || `${trunc(opts.aLabel, 16)} vs ${trunc(opts.bLabel, 16)} · Wilcoxon+BH${nTxt} · ${nSig}/${genes.length} q<0.05`);
}

function diverge(z, lim) { const t = Math.max(-1, Math.min(1, z / lim)); const a = [37, 99, 235], m = [247, 249, 252], r = [225, 29, 72];
  const c = t < 0 ? a.map((v, i) => Math.round(m[i] + (v - m[i]) * -t)) : r.map((v, i) => Math.round(m[i] + (v - m[i]) * t)); return `rgb(${c[0]},${c[1]},${c[2]})`; }

/* heatmap: neighbourhood enrichment z, rows/cols = categories present */
function heatmap(z, C, ids, labels, opts) {
  const n = ids.length, cell = Math.max(8, Math.min(16, Math.floor(((opts.w || 360) - 150) / n))), lab = 140, top = 6, w = lab + n * cell + 14, innerH = top + n * cell + 44, lim = opts.lim || 30;
  let b = ""; ids.forEach((a, i) => { b += `<text x="${lab - 5}" y="${top + i * cell + cell * 0.72}" text-anchor="end" fill="${INK2}" font-size="${Math.min(10, cell * 0.8)}">${esc(trunc(labels[a].name, 22))}</text>`;
    ids.forEach((c, j) => { const v = z[a * C + c]; b += `<rect x="${lab + j * cell}" y="${top + i * cell}" width="${cell - 1}" height="${cell - 1}" fill="${diverge(v, lim)}" data-a="${a}" data-b="${c}"><title>${esc(labels[a].name)} next to ${esc(labels[c].name)}: z = ${v.toFixed(1)}</title></rect>`; }); });
  ids.forEach((c, j) => { b += `<rect x="${lab + j * cell}" y="${top + n * cell + 3}" width="${cell - 1}" height="4" fill="${labels[c].color}"/>`; });
  const gx = lab, gy = top + n * cell + 18; for (let k = 0; k <= 20; k++) b += `<rect x="${gx + k * 6}" y="${gy}" width="6" height="7" fill="${diverge(-lim + k * lim / 10, lim)}"/>`;
  b += `<text x="${gx}" y="${gy + 19}" fill="${MUT}" font-size="8.5">z ${-lim}</text><text x="${gx + 126}" y="${gy + 19}" text-anchor="end" fill="${MUT}" font-size="8.5">+${lim}</text><text x="${gx + 140}" y="${gy + 7}" fill="${MUT}" font-size="8.5">depleted → enriched contacts</text>`;
  return wrap(w, innerH, b, opts.title || "Neighbourhood enrichment",
    opts.sub || "label-permutation z-score · row cell, column neighbour");
}

/* bars: items {name, v, color?} with v in [-1,1] (correlations) */
function bars(items, opts) {
  const w = opts.w || 170, rh = 17, innerH = 8 + items.length * rh, lab = 64, bw = w - lab - 36;
  let b = "";
  items.forEach((it, i) => { const y = 8 + i * rh; b += `<g class="pick" data-g="${it.g}"><text x="${lab - 4}" y="${y + 11}" text-anchor="end" fill="${INK}" font-size="10" font-style="italic">${esc(it.name)}</text><rect x="${lab}" y="${y + 3}" width="${Math.max(1, Math.abs(it.v) * bw).toFixed(1)}" height="9" rx="2" fill="${it.v >= 0 ? (opts.color || UP) : DN}"/><text x="${w - 2}" y="${y + 11}" text-anchor="end" fill="${MUT}" ${MONO} font-size="9.5">${it.v.toFixed(2)}</text></g>`; });
  return wrap(w, innerH, b, opts.band || "Correlation", opts.title);
}

/* counts: items {name, n, rgb?} on their own scale */
function counts(items, opts) {
  const w = opts.w || 356, rh = 17, innerH = 8 + items.length * rh, lab = 150, bw = w - lab - 64;
  const mx = Math.max(...items.map(i => i.n), 1);
  let b = "";
  items.forEach((it, i) => { const y = 8 + i * rh; b += `<text x="${lab - 5}" y="${y + 11}" text-anchor="end" fill="${INK2}" font-size="10">${esc(trunc(it.name, 26))}</text><rect x="${lab}" y="${y + 3}" width="${Math.max(1, it.n / mx * bw).toFixed(1)}" height="9" rx="2" fill="rgb(${it.rgb ? it.rgb.join(",") : "13,148,136"})"/><text x="${w - 2}" y="${y + 11}" text-anchor="end" fill="${MUT}" ${MONO} font-size="9.5">${fmtN(it.n)}</text>`; });
  return wrap(w, innerH, b, opts.band || "Cell counts", opts.title);
}

window.SVWCharts = { composition, volcano, heatmap, bars, counts, fmtP, esc, context: ctx };
})();
