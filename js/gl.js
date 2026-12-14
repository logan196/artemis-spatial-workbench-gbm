/* Artemis Spatial Workbench: WebGL2 point renderer (own implementation, MIT-style, no third-party code). */
"use strict";
const VS = `#version 300 es
precision highp float;
in vec2 a_pos; in float a_v0; in float a_v1; in float a_flag;
uniform vec2 u_center; uniform float u_scale; uniform vec2 u_vp; uniform vec2 u_pscale; uniform vec2 u_poff;
uniform float u_size; uniform float u_ysign; uniform float u_hasSel; uniform float u_dim;
uniform sampler2D u_lut0; uniform sampler2D u_lut1; uniform float u_mix; uniform float u_dpr;
out vec4 v_col; out float v_ring; out float v_px;
vec3 lut(sampler2D t, float i){ return texelFetch(t, ivec2(int(clamp(i,0.0,1023.0)),0), 0).rgb; }
void main(){
  int f = int(a_flag + 0.5);
  bool hidden = (f & 4) != 0; bool selA = (f & 1) != 0; bool selB = (f & 2) != 0; bool hi = (f & 8) != 0;
  vec2 w = a_pos * u_pscale + u_poff;
  vec2 s = (w - u_center) * u_scale; s.y *= u_ysign;
  gl_Position = vec4(s / (u_vp * 0.5), 0.0, 1.0);
  vec3 c = mix(lut(u_lut0, a_v0), lut(u_lut1, a_v1), u_mix);
  float a = 1.0;
  if (u_hasSel > 0.5 && !(selA || selB)) { c = mix(c, vec3(0.32,0.35,0.40), 0.82); a = u_dim; }
  if (hidden) { gl_PointSize = 0.0; gl_Position = vec4(2.0,2.0,2.0,1.0); }
  else gl_PointSize = max(1.7 * u_dpr, u_size * u_scale * u_dpr) * (hi ? 1.8 : 1.0);
  v_px = gl_PointSize;
  v_ring = selB ? 2.0 : (selA ? 1.0 : 0.0);
  v_col = vec4(c, a);
}`;
const FS = `#version 300 es
precision highp float;
in vec4 v_col; in float v_ring; in float v_px; uniform float u_shade; out vec4 o;
void main(){
  vec2 p = gl_PointCoord * 2.0 - 1.0; float r2 = dot(p,p);
  if (v_px < 3.5) { o = vec4(v_col.rgb * v_col.a, v_col.a); return; }
  if (r2 > 1.0) discard;
  float edge = 1.0 - smoothstep(0.72, 1.0, r2);
  vec3 c = v_col.rgb;
  if (u_shade > 0.5) { float h = clamp(1.0 - length(p - vec2(-0.35,-0.35)) * 0.9, 0.0, 1.0); c = c * (0.78 + 0.32 * (1.0 - r2)) + vec3(0.22) * h * h; }
  o = vec4(c * v_col.a, v_col.a * mix(1.0, edge, u_shade));
}`;
function compile(gl, type, src) { const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s); if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); return s; }
function hex2rgb(h) { h = h.replace("#", ""); return [parseInt(h.slice(0, 2), 16), parseInt(h.slice(2, 4), 16), parseInt(h.slice(4, 6), 16)]; }
function vivid(h) { /* display palette for a black canvas: keep hue, raise saturation, clamp lightness */
  let [r, g, b] = hex2rgb(h).map(v => v / 255); const mx = Math.max(r, g, b), mn = Math.min(r, g, b); let H = 0, S = 0, L = (mx + mn) / 2; const d = mx - mn;
  if (d > 1e-6) { S = L > 0.5 ? d / (2 - mx - mn) : d / (mx + mn); H = mx === r ? (g - b) / d + (g < b ? 6 : 0) : mx === g ? (b - r) / d + 2 : (r - g) / d + 4; H /= 6; }
  S = Math.min(1, S * 1.25 + (S > 0.05 ? 0.1 : 0)); L = Math.min(0.7, Math.max(0.5, L));
  const q = L < 0.5 ? L * (1 + S) : L + S - L * S, p = 2 * L - q; const f = t => { t = (t + 1) % 1; return t < 1 / 6 ? p + (q - p) * 6 * t : t < 1 / 2 ? q : t < 2 / 3 ? p + (q - p) * (2 / 3 - t) * 6 : p; };
  return S < 0.05 ? [L, L, L].map(v => Math.round(v * 255)) : [f(H + 1 / 3), f(H), f(H - 1 / 3)].map(v => Math.round(v * 255)); }
function liftColor(h, minL) { /* lift very dark palette entries so they read on a black canvas */
  let [r, g, b] = hex2rgb(h); const L = (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
  if (L >= minL) return [r, g, b]; const k = (minL - L) / (1 - L + 1e-6);
  return [r + (255 - r) * k, g + (255 - g) * k, b + (255 - b) * k].map(Math.round);
}
/* magma-like perceptual ramp, own stop list */
const RAMP = [[0, [12, 10, 24]], [0.18, [52, 22, 102]], [0.38, [128, 37, 129]], [0.58, [204, 63, 113]], [0.76, [248, 118, 92]], [0.9, [253, 186, 120]], [1, [252, 245, 190]]];
function rampAt(t) { for (let i = 1; i < RAMP.length; i++) { if (t <= RAMP[i][0]) { const [t0, c0] = RAMP[i - 1], [t1, c1] = RAMP[i]; const k = (t - t0) / (t1 - t0); return c0.map((v, j) => Math.round(v + (c1[j] - v) * k)); } } return RAMP[RAMP.length - 1][1]; }
function lutCategorical(colors) { const a = new Uint8Array(1024 * 4); for (let i = 0; i < 1024; i++) { const c = i < colors.length ? colors[i] : [90, 90, 90]; a.set([c[0], c[1], c[2], 255], i * 4); } return a; }
function lutRamp() { const a = new Uint8Array(1024 * 4); for (let i = 0; i < 1024; i++) { const c = rampAt(i / 1023); a.set([c[0], c[1], c[2], 255], i * 4); } return a; }
function lutTwoGene() { /* index = a*32+b, a,b in 0..31: red channel gene A, cyan gene B */
  const a = new Uint8Array(1024 * 4); for (let i = 0; i < 1024; i++) { const x = Math.floor(i / 32) / 31, y = (i % 32) / 31; a.set([Math.round(30 + 225 * x), Math.round(30 + 200 * y), Math.round(40 + 215 * y * (1 - 0.3 * x)), 255], i * 4); } return a; }

class PointView {
  constructor(canvas, opts) {
    this.c = canvas; this.o = Object.assign({ ysign: -1, size: 0.011, shade: 1, dim: 0.35 }, opts || {});
    const gl = canvas.getContext("webgl2", { antialias: false, premultipliedAlpha: true, preserveDrawingBuffer: true, alpha: true });
    if (!gl) throw new Error("WebGL2 is not available in this browser");
    this.gl = gl;
    const p = gl.createProgram(); gl.attachShader(p, compile(gl, gl.VERTEX_SHADER, VS)); gl.attachShader(p, compile(gl, gl.FRAGMENT_SHADER, FS)); gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    this.p = p; this.U = {}; ["u_center", "u_scale", "u_vp", "u_pscale", "u_poff", "u_size", "u_ysign", "u_hasSel", "u_dim", "u_lut0", "u_lut1", "u_mix", "u_dpr", "u_shade"].forEach(n => this.U[n] = gl.getUniformLocation(p, n));
    this.A = {}; ["a_pos", "a_v0", "a_v1", "a_flag"].forEach(n => this.A[n] = gl.getAttribLocation(p, n));
    this.lut = [this._tex(), this._tex()]; this.layers = {}; this.active = null;
    this.cam = { cx: 0, cy: 0, s: 1 }; this.tgt = { cx: 0, cy: 0, s: 1 }; this.mix = 1; this.mixT = 1; this.hasSel = 0; this.dirty = true; this.onframe = null;
    this.resize(); this._loop = this._loop.bind(this); requestAnimationFrame(this._loop);
  }
  _tex() { const gl = this.gl, t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1024, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, lutRamp()); return t; }
  setLut(i, data) { const gl = this.gl; gl.bindTexture(gl.TEXTURE_2D, this.lut[i]); gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, 1024, 1, gl.RGBA, gl.UNSIGNED_BYTE, data); this.dirty = true; }
  /* layer: {n, pos (Float32Array|Uint16Array interleaved), pscale, poff} */
  addLayer(name, L) {
    const gl = this.gl; const vao = gl.createVertexArray(); gl.bindVertexArray(vao);
    const lay = Object.assign({ vao, bufs: {} }, L);
    if (L.interleaved) { /* atlas: [u16 x, u16 y, u8 c, u8 d] stride 6, split into tightly packed buffers for portable vertex fetch */
      const n = L.n, src = L.interleaved, u16 = new Uint16Array(src.buffer, src.byteOffset, (n * 6) >> 1), pos = new Uint16Array(n * 2), cols = { 4: new Float32Array(n), 5: new Float32Array(n) };
      for (let i = 0; i < n; i++) { pos[2 * i] = u16[3 * i]; pos[2 * i + 1] = u16[3 * i + 1]; cols[4][i] = src[6 * i + 4]; cols[5][i] = src[6 * i + 5]; }
      const b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, pos, gl.STATIC_DRAW); lay.bufs.pos = b;
      gl.enableVertexAttribArray(this.A.a_pos); gl.vertexAttribPointer(this.A.a_pos, 2, gl.UNSIGNED_SHORT, true, 0, 0);
      for (const k of [4, 5]) { const cb = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, cb); gl.bufferData(gl.ARRAY_BUFFER, cols[k], gl.STATIC_DRAW); lay.bufs["c" + k] = cb; }
      lay.valOffset = { class: 4, division: 5, 0: 4, 1: 5 }; lay.cur = 4; lay.prev = 4; this._bindVals(lay, true);
    } else {
      const b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, L.pos, gl.STATIC_DRAW); lay.bufs.pos = b;
      gl.enableVertexAttribArray(this.A.a_pos); gl.vertexAttribPointer(this.A.a_pos, 2, gl.FLOAT, false, 0, 0);
      for (const k of ["v0", "v1"]) { const vb = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, vb); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(L.n), gl.DYNAMIC_DRAW); lay.bufs[k] = vb; gl.enableVertexAttribArray(this.A["a_" + k]); gl.vertexAttribPointer(this.A["a_" + k], 1, gl.FLOAT, false, 0, 0); }
    }
    const fb = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, fb); gl.bufferData(gl.ARRAY_BUFFER, new Uint8Array(L.n), gl.DYNAMIC_DRAW); lay.bufs.flag = fb;
    gl.enableVertexAttribArray(this.A.a_flag); gl.vertexAttribPointer(this.A.a_flag, 1, gl.UNSIGNED_BYTE, false, 0, 0);
    gl.bindVertexArray(null); this.layers[name] = lay; return lay;
  }
  _bindVals(lay, keepBound) { const gl = this.gl; gl.bindVertexArray(lay.vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, lay.bufs["c" + lay.prev]); gl.enableVertexAttribArray(this.A.a_v0); gl.vertexAttribPointer(this.A.a_v0, 1, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, lay.bufs["c" + lay.cur]); gl.enableVertexAttribArray(this.A.a_v1); gl.vertexAttribPointer(this.A.a_v1, 1, gl.FLOAT, false, 0, 0); if (!keepBound) gl.bindVertexArray(null); }
  use(name) { this.active = this.layers[name]; this.dirty = true; }
  /* new paint: values (Float32Array) or atlas column, LUT bytes; animates from previous paint */
  paint(values, lutBytes, animate = true) {
    const gl = this.gl, lay = this.active; if (!lay) return;
    // copy current slot to slot 0
    gl.bindTexture(gl.TEXTURE_2D, this.lut[0]); gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, 1024, 1, gl.RGBA, gl.UNSIGNED_BYTE, this._lutCur || lutBytes);
    this.setLut(1, lutBytes); this._lutCur = lutBytes;
    if (lay.interleaved) { lay.prev = lay.cur; lay.cur = lay.valOffset[values]; this._bindVals(lay); }
    else {
      const prev = lay.curVals || values;
      gl.bindBuffer(gl.ARRAY_BUFFER, lay.bufs.v0); gl.bufferSubData(gl.ARRAY_BUFFER, 0, prev);
      gl.bindBuffer(gl.ARRAY_BUFFER, lay.bufs.v1); gl.bufferSubData(gl.ARRAY_BUFFER, 0, values); lay.curVals = values;
    }
    this.mix = animate ? 0 : 1; this.mixStart = performance.now(); this.dirty = true;
  }
  setFlags(flags, hasSel) { const gl = this.gl, lay = this.active; gl.bindBuffer(gl.ARRAY_BUFFER, lay.bufs.flag); gl.bufferSubData(gl.ARRAY_BUFFER, 0, flags); this.hasSel = hasSel ? 1 : 0; this.dirty = true; }
  resize() { const r = this.c.getBoundingClientRect(), d = Math.min(2, window.devicePixelRatio || 1); this.dpr = d; this.w = Math.max(10, r.width); this.h = Math.max(10, r.height);
    this.c.width = Math.round(this.w * d); this.c.height = Math.round(this.h * d); this.dirty = true; }
  fit(b, pad = 0.06, animate = true) { const [x0, x1, y0, y1] = b; const s = Math.min(this.w / (x1 - x0), this.h / (y1 - y0)) * (1 - 2 * pad);
    this.tgt = { cx: (x0 + x1) / 2, cy: (y0 + y1) / 2, s }; if (!animate) this.cam = Object.assign({}, this.tgt); this.dirty = true; }
  flyTo(cx, cy, s) { this.tgt = { cx, cy, s }; this.dirty = true; }
  zoomAt(px, py, f) { const w = this.toWorld(px, py, this.tgt); const s = Math.max(1e-3, Math.min(this.tgt.s * f, 1e6)); this.tgt = { s, cx: w[0] - (px - this.w / 2) / s, cy: w[1] - (this.o.ysign < 0 ? (py - this.h / 2) : -(py - this.h / 2)) / s }; this.dirty = true; }
  panBy(dx, dy) { this.tgt.cx -= dx / this.tgt.s; this.tgt.cy -= (this.o.ysign < 0 ? dy : -dy) / this.tgt.s; this.cam.cx -= dx / this.cam.s; this.cam.cy -= (this.o.ysign < 0 ? dy : -dy) / this.cam.s; this.dirty = true; }
  toWorld(px, py, c) { c = c || this.cam; return [c.cx + (px - this.w / 2) / c.s, c.cy + (this.o.ysign < 0 ? (py - this.h / 2) : -(py - this.h / 2)) / c.s]; }
  toScreen(wx, wy) { const c = this.cam; return [(wx - c.cx) * c.s + this.w / 2, (this.o.ysign < 0 ? (wy - c.cy) : -(wy - c.cy)) * c.s + this.h / 2]; }
  viewBounds() { const a = this.toWorld(0, 0), b = this.toWorld(this.w, this.h); return [Math.min(a[0], b[0]), Math.max(a[0], b[0]), Math.min(a[1], b[1]), Math.max(a[1], b[1])]; }
  _loop(t) {
    const c = this.cam, g = this.tgt, k = 0.18; let moving = false;
    for (const key of ["cx", "cy"]) { const d = g[key] - c[key]; if (Math.abs(d) * c.s > 0.05) { c[key] += d * k; moving = true; } else c[key] = g[key]; }
    const ls = Math.log(g.s / c.s); if (Math.abs(ls) > 0.002) { c.s *= Math.exp(ls * k); moving = true; } else c.s = g.s;
    if (this.mix < 1) { this.mix = Math.min(1, (t - this.mixStart) / 450); moving = true; }
    if (moving || this.dirty) { this.draw(); this.dirty = false; if (this.onframe) this.onframe(moving); this._settled = false; }
    else if (!this._settled) { this._settled = true; if (this.onsettle) this.onsettle(); }
    requestAnimationFrame(this._loop);
  }
  draw() {
    const gl = this.gl, lay = this.active; gl.viewport(0, 0, this.c.width, this.c.height);
    if (this.transparent) { gl.clearColor(0, 0, 0, 0); } else { const bg = this.o.bg || [0.027, 0.031, 0.043]; gl.clearColor(bg[0], bg[1], bg[2], 1); } gl.clear(gl.COLOR_BUFFER_BIT);
    if (!lay) return; gl.useProgram(this.p); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    const U = this.U, c = this.cam;
    gl.uniform2f(U.u_center, c.cx, c.cy); gl.uniform1f(U.u_scale, c.s); gl.uniform2f(U.u_vp, this.w, this.h);
    gl.uniform2f(U.u_pscale, lay.pscale[0], lay.pscale[1]); gl.uniform2f(U.u_poff, lay.poff[0], lay.poff[1]);
    const ease = this.mix * this.mix * (3 - 2 * this.mix);
    gl.uniform1f(U.u_size, lay.size || this.o.size); gl.uniform1f(U.u_ysign, this.o.ysign); gl.uniform1f(U.u_hasSel, this.hasSel); gl.uniform1f(U.u_dim, this.o.dim);
    gl.uniform1f(U.u_mix, ease); gl.uniform1f(U.u_dpr, this.dpr); gl.uniform1f(U.u_shade, this.o.shade);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.lut[0]); gl.uniform1i(U.u_lut0, 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.lut[1]); gl.uniform1i(U.u_lut1, 1);
    gl.bindVertexArray(lay.vao); gl.drawArrays(gl.POINTS, 0, lay.n); gl.bindVertexArray(null);
  }
}
/* uniform grid index for hover picking and fast box queries */
class GridIndex {
  constructor(x, y, n, cell) { let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (let i = 0; i < n; i++) { const a = x(i), b = y(i); if (a < x0) x0 = a; if (a > x1) x1 = a; if (b < y0) y0 = b; if (b > y1) y1 = b; }
    this.x0 = x0; this.y0 = y0; this.cell = cell; this.nx = Math.ceil((x1 - x0) / cell) + 1; this.ny = Math.ceil((y1 - y0) / cell) + 1;
    const cnt = new Uint32Array(this.nx * this.ny + 1), key = new Uint32Array(n);
    for (let i = 0; i < n; i++) { const k = Math.floor((x(i) - x0) / cell) + Math.floor((y(i) - y0) / cell) * this.nx; key[i] = k; cnt[k + 1]++; }
    for (let k = 0; k < cnt.length - 1; k++) cnt[k + 1] += cnt[k];
    const fill = cnt.slice(), ids = new Uint32Array(n); for (let i = 0; i < n; i++) ids[fill[key[i]]++] = i;
    this.start = cnt; this.ids = ids; this.x = x; this.y = y; }
  nearest(px, py, r) { const c = this.cell, i0 = Math.floor((px - r - this.x0) / c), i1 = Math.floor((px + r - this.x0) / c), j0 = Math.floor((py - r - this.y0) / c), j1 = Math.floor((py + r - this.y0) / c);
    let best = -1, bd = r * r;
    for (let j = Math.max(0, j0); j <= Math.min(this.ny - 1, j1); j++) for (let i = Math.max(0, i0); i <= Math.min(this.nx - 1, i1); i++) { const k = i + j * this.nx;
      for (let q = this.start[k]; q < this.start[k + 1]; q++) { const id = this.ids[q], dx = this.x(id) - px, dy = this.y(id) - py, d = dx * dx + dy * dy; if (d < bd) { bd = d; best = id; } } }
    return best; }
}
function pointInPoly(px, py, poly) { let inside = false; for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) { const xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
  if (((yi > py) !== (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi + 1e-12) + xi)) inside = !inside; } return inside; }
window.SVW = { vivid, PointView, GridIndex, pointInPoly, hex2rgb, liftColor, lutCategorical, lutRamp, lutTwoGene, rampAt };
