/* gate.js: access gate for public *.github.io mirrors only — inert everywhere else.
   Client-side by nature (static host): a polite fence for sharing demo links,
   not a vault. The underlying datasets are public-licensed (CC BY 4.0 / GEO). */
(function () {
  "use strict";
  if (!/\.github\.io$/i.test(location.hostname)) return;
  if (/\/app\//.test(location.pathname)) return; /* inside an encrypted portal wrapper: its own password gate is the access control */
  var OK = "537c06ff70f07dc8c5775ee1734a61d55fc0d96b603c16aa89d864a75cef16d0";
  try { if (localStorage.getItem("svw_gate") === OK) return; } catch (e) {}

  var ov = document.createElement("div");
  ov.id = "gateOv";
  ov.style.cssText = "position:fixed;inset:0;z-index:99999;background:#07080b;display:flex;align-items:center;justify-content:center;font-family:Inter,system-ui,sans-serif;";
  ov.innerHTML =
    '<div style="max-width:380px;width:90%;text-align:center">' +
    '<div style="font-size:11px;letter-spacing:.22em;color:#5ED3C6;text-transform:uppercase;margin-bottom:14px">Artemis Biolabs</div>' +
    '<div style="font-size:20px;font-weight:600;color:#e6edf0;margin-bottom:6px">Spatial Workbench</div>' +
    '<div style="font-size:13px;color:#9aa7b2;margin-bottom:22px">This preview is access-gated. Enter the access phrase you were given.</div>' +
    '<form id="gateF" style="display:flex;gap:8px">' +
    '<input id="gateQ" type="password" autocomplete="off" placeholder="Access phrase" style="flex:1;padding:10px 12px;border-radius:8px;border:1px solid #2a323c;background:#0d1117;color:#e6edf0;font-size:14px;outline:none">' +
    '<button type="submit" style="padding:10px 18px;border-radius:8px;border:0;background:#5ED3C6;color:#07252b;font-weight:600;font-size:14px;cursor:pointer">Enter</button>' +
    '</form>' +
    '<div id="gateE" style="font-size:12px;color:#ffb547;margin-top:12px;min-height:16px"></div>' +
    '<div style="font-size:11px;color:#55606b;margin-top:18px">All analysis runs in your browser on published, openly licensed data.</div>' +
    "</div>";

  function mount() {
    document.body.appendChild(ov);
    var q = ov.querySelector("#gateQ"), err = ov.querySelector("#gateE");
    q.focus();
    ov.querySelector("#gateF").addEventListener("submit", function (e) {
      e.preventDefault();
      var v = q.value;
      if (!v) return;
      if (!(window.crypto && crypto.subtle)) { err.textContent = "This browser cannot verify the phrase (no WebCrypto)."; return; }
      crypto.subtle.digest("SHA-256", new TextEncoder().encode(v)).then(function (buf) {
        var h = Array.from(new Uint8Array(buf)).map(function (b) { return b.toString(16).padStart(2, "0"); }).join("");
        if (h === OK) {
          try { localStorage.setItem("svw_gate", h); } catch (e2) {}
          ov.remove();
        } else {
          err.textContent = "That phrase is not right.";
          q.select();
        }
      });
    });
  }
  if (document.body) mount(); else document.addEventListener("DOMContentLoaded", mount);
})();
