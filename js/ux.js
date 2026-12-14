/* ux.js: draggable dividers for every split (left rail | stage | right panel, and tissue | UMAP).
   Pointer drag, arrow keys on a focused divider, double-click to reset, widths persisted locally. */
(function () {
  "use strict";
  const $ = s => document.querySelector(s);
  const LSK = "svw_layout";
  const store = () => { try { return JSON.parse(localStorage.getItem(LSK) || "{}") || {}; } catch (e) { return {}; } };
  const save = o => { try { localStorage.setItem(LSK, JSON.stringify(o)); } catch (e) {} };

  function initKeys() {
    const btn = $("#keysMore"), pop = $("#keysPop");
    if (!btn || !pop) return;
    const set = on => { pop.classList.toggle("on", on); btn.setAttribute("aria-expanded", String(on)); };
    btn.addEventListener("click", e => { e.stopPropagation(); set(!pop.classList.contains("on")); });
    document.addEventListener("click", e => { if (!pop.contains(e.target)) set(false); });
    document.addEventListener("keydown", e => { if (e.key === "Escape") set(false); });
  }

  function init() {
    initKeys();
    const ws = $(".ws"); if (!ws) return;
    const st = store();
    const cl = (v, lo, hi) => Math.min(hi, Math.max(lo, +v || lo));
    if (st.railW) ws.style.setProperty("--railW", cl(st.railW, 200, 460) + "px");
    if (st.rightW) ws.style.setProperty("--rightW", cl(st.rightW, 280, 640) + "px");
    const pT = $(".pT"), pU = $(".pU");
    if (st.tfrac && pT) pT.style.flex = cl(st.tfrac, 0.35, 5);

    const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

    function colDrag(gut, key, varName, lo, hi, fromRight) {
      if (!gut) return;
      let x0 = 0, w0 = 0;
      const width = () => { const raw = getComputedStyle(ws).getPropertyValue(varName).trim(); return parseFloat(raw) || (key === "railW" ? 286 : 384); };
      const apply = w => { ws.style.setProperty(varName, clamp(w, lo, hi) + "px"); };
      gut.addEventListener("pointerdown", e => {
        gut.setPointerCapture(e.pointerId); gut.classList.add("drag"); document.body.classList.add("resizing");
        x0 = e.clientX; w0 = width();
        const move = ev => apply(w0 + (fromRight ? x0 - ev.clientX : ev.clientX - x0));
        const up = () => { gut.classList.remove("drag"); document.body.classList.remove("resizing"); gut.removeEventListener("pointermove", move); gut.removeEventListener("pointerup", up); const o = store(); o[key] = Math.round(width()); save(o); };
        gut.addEventListener("pointermove", move); gut.addEventListener("pointerup", up); gut.addEventListener("pointercancel", up, { once: true });
      });
      gut.addEventListener("dblclick", () => { ws.style.removeProperty(varName); const o = store(); delete o[key]; save(o); });
      gut.addEventListener("keydown", e => {
        const d = e.key === "ArrowLeft" ? -16 : e.key === "ArrowRight" ? 16 : 0; if (!d) return; e.preventDefault();
        apply(width() + (fromRight ? -d : d)); const o = store(); o[key] = Math.round(width()); save(o);
      });
    }
    colDrag($("#gutL"), "railW", "--railW", 200, 460, false);
    colDrag($("#gutR"), "rightW", "--rightW", 280, 640, true);

    const gp = $("#gutP");
    if (gp && pT && pU) {
      const apply = f => { pT.style.flex = clamp(f, 0.35, 5); const o = store(); o.tfrac = +clamp(f, 0.35, 5).toFixed(3); save(o); };
      gp.addEventListener("pointerdown", e => {
        gp.setPointerCapture(e.pointerId); gp.classList.add("drag"); document.body.classList.add("resizing");
        const move = ev => {
          const rT = pT.getBoundingClientRect(), rU = pU.getBoundingClientRect();
          const total = rU.right - rT.left - gp.offsetWidth; const wT = clamp(ev.clientX - rT.left, 60, total - 60);
          apply((wT / (total - wT)) * (parseFloat(getComputedStyle(pU).flexGrow) || 1));
        };
        const up = () => { gp.classList.remove("drag"); document.body.classList.remove("resizing"); gp.removeEventListener("pointermove", move); gp.removeEventListener("pointerup", up); };
        gp.addEventListener("pointermove", move); gp.addEventListener("pointerup", up); gp.addEventListener("pointercancel", up, { once: true });
      });
      gp.addEventListener("dblclick", () => { pT.style.flex = ""; const o = store(); delete o.tfrac; save(o); });
      gp.addEventListener("keydown", e => {
        const d = e.key === "ArrowLeft" ? -0.08 : e.key === "ArrowRight" ? 0.08 : 0; if (!d) return; e.preventDefault();
        apply((parseFloat(getComputedStyle(pT).flexGrow) || 1.75) + d);
      });
    }
  }
  window.addEventListener("DOMContentLoaded", init);
})();
