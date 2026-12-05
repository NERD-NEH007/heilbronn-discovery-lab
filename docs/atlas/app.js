/* Heilbronn Atlas app (v2: landing page, animated stage; v1 step 2: shell + View). Classic script; needs geometry.js (window.HG). */
(function () {
  "use strict";
  const $ = s => document.querySelector(s);
  const NS = "http://www.w3.org/2000/svg";
  const CONTAINERS = [["triangle", "Triangle"], ["square", "Unit square"], ["disk", "Unit disk"], ["hull", "Own hull"]];
  let DATA = null, STATE = { c: "disk", a: false, n: 10, t: "view", f: "exact", rot: 0 }, VIEW = null;

  // ---- data: fetch data/atlas.json, check its sha256 against the pin; on any failure use the embedded copy ----------
  async function sha256hex(buf) {
    const h = await crypto.subtle.digest("SHA-256", buf);
    return Array.from(new Uint8Array(h)).map(b => b.toString(16).padStart(2, "0")).join("");
  }
  async function loadData() {
    const embedded = JSON.parse($("#atlas-data").textContent);
    const pin = document.body.dataset.pin;
    try {
      const r = await fetch("data/atlas.json", { cache: "no-store" });
      if (!r.ok) throw new Error("http " + r.status);
      const buf = await r.arrayBuffer();
      if ((await sha256hex(buf)) !== pin) throw new Error("pin");
      $("#datastate").textContent = "Data: data/atlas.json (sha256 checked).";
      return JSON.parse(new TextDecoder().decode(buf));
    } catch (e) {
      $("#datastate").textContent = e.message === "pin" ? "Data check failed, using built-in copy." :
        "Data: built-in copy (offline).";
      return embedded;
    }
  }

  // ---- state <-> URL ------------------------------------------------------------------------------------------------
  function readHash() {
    const h = new URLSearchParams(location.hash.slice(1));
    if (h.get("c")) STATE.c = h.get("c");
    if (h.get("n")) STATE.n = parseInt(h.get("n"), 10);
    STATE.a = h.get("a") === "1";
    if (h.get("t")) STATE.t = h.get("t");
    if (h.get("f")) STATE.f = h.get("f");
    if (h.get("r")) STATE.rot = parseFloat(h.get("r")) || 0;
    STATE.p = h.get("p") || "";                 // Sandbox points (display frame), shareable
    STATE.home = location.hash.length < 2 || h.has("home");   // landing page
  }
  function writeHash() {
    const h = new URLSearchParams({ c: STATE.c, n: STATE.n, a: STATE.a ? "1" : "0", t: STATE.t, f: STATE.f });
    if (STATE.c === "disk" && STATE.rot) h.set("r", STATE.rot.toFixed(1));
    if (STATE.t === "sandbox" && STATE.p) h.set("p", STATE.p);
    history.replaceState(null, "", "#" + h.toString());
  }
  const entries = () => DATA.payload.entries;
  const available = (c, a) => entries().filter(e => e.container === c && !!e.corners_in_set === !!a).map(e => e.n).sort((x, y) => x - y);
  const current = () => entries().find(e => e.container === STATE.c && e.n === STATE.n && !!e.corners_in_set === !!STATE.a);

  function normalizeState() {
    let ns = available(STATE.c, STATE.a);
    if (!ns.length && STATE.c === "triangle") { STATE.a = !STATE.a; ns = available(STATE.c, STATE.a); }
    if (!ns.length) { STATE.c = "disk"; STATE.a = false; ns = available("disk", false); }
    if (ns.indexOf(STATE.n) < 0) STATE.n = ns[ns.length - 1];
  }

  // ---- pickers ------------------------------------------------------------------------------------------------------
  function renderPickers() {
    const box = $("#containers"); box.textContent = "";
    for (const [c, label] of CONTAINERS) {
      const b = document.createElement("button");
      b.className = "chip"; b.textContent = label; b.setAttribute("aria-pressed", String(STATE.c === c));
      const has = available(c, false).length + available(c, true).length > 0;
      b.disabled = !has; if (!has) b.title = "No published proved result yet";
      b.onclick = () => { STATE.c = c; STATE.a = false; STATE.rot = 0; normalizeState(); update(); };
      box.appendChild(b);
    }
    const an = $("#anchored");
    an.hidden = STATE.c !== "triangle";
    an.querySelector("input").checked = STATE.a;
    const ns = available(STATE.c, STATE.a), i = ns.indexOf(STATE.n);
    $("#nval").textContent = STATE.n;
    $("#nprev").disabled = i <= 0; $("#nnext").disabled = i >= ns.length - 1;
    $("#navail").textContent = "Available n: " + ns.join(", ");
  }

  // ---- stage --------------------------------------------------------------------------------------------------------
  function el(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e); return e;
  }
  function baseView(e) {
    const P = (e && e.points ? e.points : []).map(p => [HG.num(p[0]), HG.num(p[1])]);
    const v = { P0: P, handles: null, ref: null, shape: null };
    if (!P.length) return v;              // sandbox-only entries (no proved optimum): nothing to draw in View
    if (e.container === "triangle") {
      v.ref = [[0, 0], [1, 0], [0, 1]];
      v.handles = [[-0.95, -0.62], [0.95, -0.62], [0, 1.02]];
      v.shape = "frame";
    } else if (e.container === "hull") {
      const H = HG.hull(P); const W = HG.whiten(P, H);
      v.P0 = W; v.ref = [W[H[0]], W[H[Math.floor(H.length / 3)]], W[H[Math.floor(2 * H.length / 3)]]];
      v.handles = v.ref.map(p => p.slice()); v.shape = "hull";
    } else if (e.container === "square") {
      v.P0 = P.map(p => [(p[0] - 0.5) * 1.8, (p[1] - 0.5) * 1.8]); v.shape = "square";
    } else { v.P0 = P.map(p => [p[0] * 0.95, p[1] * 0.95]); v.shape = "disk"; }
    return v;
  }
  function displayPoints() {
    const v = VIEW;
    if (v.handles) { const f = HG.affineFrom(v.ref, v.handles); return v.P0.map(f); }
    if (v.shape === "disk" && STATE.rot) {
      const a = STATE.rot * Math.PI / 180, c = Math.cos(a), s = Math.sin(a);
      return v.P0.map(p => [c * p[0] - s * p[1], s * p[0] + c * p[1]]);
    }
    return v.P0;
  }
  // Stage (v2): stronger colors, a legend, animated transitions (points move to their new places, the ties fade in),
  // a slow pulse on the tied triangles (CSS; off under prefers-reduced-motion).
  let CURP = null, ANIM = 0;
  const reduced = () => matchMedia("(prefers-reduced-motion: reduce)").matches;
  function legend(items) {
    const L = $("#legend"); L.textContent = "";
    for (const [cls, label] of items) {
      const s = document.createElement("span"); s.className = "li";
      const sw = document.createElement("i"); sw.className = "sw " + cls; sw.setAttribute("aria-hidden", "true");
      s.appendChild(sw); s.appendChild(document.createTextNode(label)); L.appendChild(s);
    }
    L.hidden = !items.length;
  }
  function renderStage(Pover, s) {
    const e = current(), svg = $("#stage"); svg.textContent = "";
    const g = el("g", { transform: "scale(1,-1)" }, svg);
    if (!e || e.sandbox_only) {
      $("#live").textContent = "No proved optimal configuration: the exact value is open. Open the Sandbox to try configurations against the " +
        "proved bound.";
      legend([]); return;
    }
    const anim = Pover != null, P = anim ? Pover : displayPoints(); CURP = P;
    const cg = el("g", anim ? { opacity: s.toFixed(3) } : {}, g);
    if (VIEW.shape === "frame") el("polygon", { points: VIEW.handles.map(p => p.join(",")).join(" "), class: "container" }, cg);
    if (VIEW.shape === "square") el("rect", { x: -0.9, y: -0.9, width: 1.8, height: 1.8, class: "container" }, cg);
    if (VIEW.shape === "disk") el("circle", { cx: 0, cy: 0, r: 0.95, class: "container" }, cg);
    const H = HG.hull(P);
    el("polygon", { points: H.map(i => P[i].join(",")).join(" "), class: "hull" }, g);
    const tg = el("g", anim ? { opacity: Math.max(0, (s - 0.5) / 0.5).toFixed(3) } : {}, g);
    e.ties.forEach((t, k) => {
      const tp = el("polygon", { points: t.map(i => P[i].join(",")).join(" "), class: "tie", style: "animation-delay:" + (-0.17 * k).toFixed(2) + "s" }, tg);
      el("title", {}, tp).textContent = "Triangle " + t.map(i => i + 1).join(", ") + ": one of the " + e.ties.length + " smallest";
    });
    const Hs = new Set(H);
    P.forEach((p, i) => el("circle", { cx: p[0], cy: p[1], r: 0.024, class: "pt" + (Hs.has(i) ? "" : " int") }, g));
    if (anim) return;
    if (VIEW.handles) VIEW.handles.forEach((h, k) => {
      const c = el("circle", { cx: h[0], cy: h[1], r: 0.035, class: "handle", tabindex: 0, role: "slider",
        "aria-label": "Affine handle " + (k + 1) + ": drag or use arrow keys; the ratio does not change" }, g);
      c.addEventListener("pointerdown", ev => startDrag(ev, k));
      c.addEventListener("keydown", ev => keyMove(ev, k));
    });
    const items = [["tie", "Smallest triangles (" + e.ties.length + ", tied)"], ["pt", "Hull vertex"]];
    if (H.length < P.length) items.push(["int", "Interior point"]);
    items.push(["hullline", "Convex hull"]);
    if (VIEW.shape !== "hull") items.push(["cont", VIEW.shape === "frame" ? "Triangle" : VIEW.shape === "square" ? "Unit square" : "Unit disk"]);
    if (VIEW.handles) items.push(["hdl", "Handle (drag)"]);
    legend(items);
    // live check (floating point): least triangle / reference area
    const mt = HG.minTriangle(P);
    let ratio, ref;
    if (VIEW.shape === "frame") { ref = Math.abs(HG.det(...VIEW.handles)); ratio = mt.m / ref; }
    else if (VIEW.shape === "hull") { ratio = mt.m / HG.area2(P, H); }
    else if (VIEW.shape === "square") { ratio = mt.m / 2 / (1.8 * 1.8); }
    else { ratio = mt.m / 2 / (0.95 * 0.95); }
    $("#live").textContent = "Live (floating point): least triangle / " +
      (VIEW.shape === "hull" ? "hull area" : VIEW.shape === "frame" ? "triangle area" : "container scale") + " = " + ratio.toFixed(12);
  }
  function animateTo(fromP) {
    cancelAnimationFrame(ANIM); ANIM = 0;
    const e = current(), to = e && e.points && !e.sandbox_only ? displayPoints() : [];
    if (!to.length || reduced()) { renderStage(); return; }
    if (!fromP || !fromP.length) fromP = [[0, 0]];
    const cx = fromP.reduce((a, p) => a + p[0], 0) / fromP.length, cy = fromP.reduce((a, p) => a + p[1], 0) / fromP.length;
    const used = new Set();
    const start = to.map(p => {                    // greedy nearest old point; new extra points grow from the centroid
      let b = -1, bd = Infinity;
      fromP.forEach((q, i) => { if (used.has(i)) return; const d = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2; if (d < bd) { bd = d; b = i; } });
      if (b < 0 || fromP.length === 1) return [cx, cy];
      used.add(b); return fromP[b];
    });
    const t0 = performance.now(), D = 700;
    const frame = now => {
      const t = Math.min(1, (now - t0) / D), s = t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;
      if (t >= 1) { ANIM = 0; renderStage(); return; }
      renderStage(to.map((p, j) => [start[j][0] + (p[0] - start[j][0]) * s, start[j][1] + (p[1] - start[j][1]) * s]), s);
      ANIM = requestAnimationFrame(frame);
    };
    ANIM = requestAnimationFrame(frame);
  }
  // pointer / keyboard drag of affine handles
  function toUser(svg, ev) {
    const pt = svg.createSVGPoint(); pt.x = ev.clientX; pt.y = ev.clientY;
    const q = pt.matrixTransform(svg.getScreenCTM().inverse()); return [q.x, -q.y];
  }
  function startDrag(ev, k) {
    ev.preventDefault(); const svg = $("#stage"); svg.setPointerCapture(ev.pointerId);
    const move = e2 => { VIEW.handles[k] = toUser(svg, e2); renderStage(); };
    const up = () => { svg.removeEventListener("pointermove", move); svg.removeEventListener("pointerup", up); };
    svg.addEventListener("pointermove", move); svg.addEventListener("pointerup", up);
  }
  function keyMove(ev, k) {
    const d = ev.shiftKey ? 0.005 : 0.02, h = VIEW.handles[k];
    const m = { ArrowLeft: [-d, 0], ArrowRight: [d, 0], ArrowUp: [0, d], ArrowDown: [0, -d] }[ev.key];
    if (!m) return; ev.preventDefault(); h[0] += m[0]; h[1] += m[1]; renderStage();
    const again = document.querySelectorAll(".handle")[k]; if (again) again.focus();
  }

  // ---- View panel ---------------------------------------------------------------------------------------------------
  function renderView() {
    const e = current(), box = $("#panel-view"); box.textContent = "";
    if (!e) return;
    const add = (tag, cls, text) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; box.appendChild(x); return x; };
    add("h2", null, titleOf(e));
    const st = add("div", "status"); st.innerHTML = '<span class="mk" aria-hidden="true"></span>';
    st.appendChild(document.createTextNode(e.status));
    const tg = add("div", "toggle"); tg.setAttribute("role", "group"); tg.setAttribute("aria-label", "Value format");
    for (const [f, lab] of [["exact", "Exact"], ["decimal", "Decimal"]]) {
      const b = document.createElement("button"); b.textContent = lab; b.setAttribute("aria-pressed", String(STATE.f === f));
      b.onclick = () => { STATE.f = f; update(); }; tg.appendChild(b);
    }
    const v = e.value;
    add("div", "value", STATE.f === "exact" ? v.text : (v.decimal + (e.sandbox_only ? " (upper bound)" : "…")));
    if (e.statement) add("p", "small", e.statement);
    if (e.note) add("p", "note warn", e.note);
    const dl = add("dl", "kv");
    const kv = (k, val, href) => { const dt = document.createElement("dt"); dt.textContent = k; const dd = document.createElement("dd");
      if (href) { const a = document.createElement("a"); a.href = href; a.textContent = val; a.rel = "noopener"; dd.appendChild(a); } else dd.textContent = val;
      dl.appendChild(dt); dl.appendChild(dd); };
    kv("Points", String(e.n) + (e.corners_in_set ? " (three are the corners)" : ""));
    if (e.ties) kv("Tied triangles", String(e.ties.length));
    kv("Paper", "doi:" + e.doi, "https://doi.org/" + e.doi);
    if (e.source && e.source.file) kv("File", e.source.file + " (md5 " + e.source.md5.slice(0, 8) + "…)");
    if (e.points_exact) kv("Exact points", e.points_exact);
    if (e.points_note) kv("Stored points", e.points_note);
    if (e.affine_invariant && !e.sandbox_only) add("p", "small", "The value is affine-invariant: drag the round handles; the configuration follows by an affine map and the ratio stays the same.");
    if (e.rotatable) {
      const lab = add("label", "small", "Rotate (degrees) ");
      const r = document.createElement("input"); r.type = "range"; r.min = -180; r.max = 180; r.step = 1; r.value = STATE.rot;
      r.setAttribute("aria-label", "Rotate the configuration");
      r.oninput = () => { STATE.rot = parseFloat(r.value); writeHash(); renderStage(); };
      lab.appendChild(r);
    }
    const row = add("div", "row");
    const reset = document.createElement("button"); reset.className = "btn"; reset.textContent = "Reset view";
    reset.onclick = () => { STATE.rot = 0; VIEW = baseView(e); update(); }; row.appendChild(reset);
  }
  function titleOf(e) {
    if (e.container === "triangle" && e.corners_in_set) return e.n + " points in a triangle, corners included (V" + e.n + ")";
    return { triangle: e.n + " points in a triangle", square: e.n + " points in the unit square", disk: e.n + " points in the unit disk",
      hull: e.n + " points and their convex hull" }[e.container];
  }

  // ---- tabs, update ---------------------------------------------------------------------------------------------
  function renderTabs() {
    for (const b of document.querySelectorAll(".tabs button")) {
      const on = b.dataset.tab === STATE.t; b.setAttribute("aria-selected", String(on)); b.tabIndex = on ? 0 : -1;
      $("#panel-" + b.dataset.tab).hidden = !on;
    }
  }
  let lastKey = null;
  function update() {
    $("#home").hidden = !STATE.home; $("main.atlas").hidden = !!STATE.home;
    if (STATE.home) { if (window.HOME) window.HOME.render(); history.replaceState(null, "", "#home"); window.scrollTo(0, 0); return; }
    normalizeState();
    const key = STATE.c + STATE.n + STATE.a, changed = key !== lastKey;
    if (changed) { VIEW = baseView(current()); lastKey = key; }
    renderPickers(); renderTabs(); renderView();
    if (STATE.t === "sandbox" && window.SANDBOX) { cancelAnimationFrame(ANIM); ANIM = 0; window.SANDBOX.render(); }
    else if (changed) animateTo(CURP); else if (!ANIM) renderStage();
    if (STATE.t === "export" && window.EXPORT) window.EXPORT.render();
    if (STATE.t === "verify" && window.VERIFY) window.VERIFY.render();
    if (STATE.t === "map" && window.PROOFMAP) window.PROOFMAP.render();
    document.body.classList.toggle("mapmode", STATE.t === "map");   // the map gets a wider column
    writeHash();
  }
  window.ATLAS = { $: $, el: el, NS: NS, current: () => current(), state: () => STATE, view: () => VIEW,
    entries: () => entries(), baseView: e => baseView(e), legend: items => legend(items),
    displayPoints: () => displayPoints(), titleOf: e => titleOf(e), update: () => update(), writeHash: () => writeHash() };
  function step(d) { const ns = available(STATE.c, STATE.a), i = ns.indexOf(STATE.n); if (ns[i + d] != null) { STATE.n = ns[i + d]; STATE.rot = 0; STATE.p = ""; update(); } }

  // ---- theme ------------------------------------------------------------------------------------------------------
  function initTheme() {
    const saved = localStorage.getItem("atlas-theme"); if (saved) document.documentElement.dataset.theme = saved;
    $("#theme").onclick = () => {
      const cur = document.documentElement.dataset.theme || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
      const nxt = cur === "dark" ? "light" : "dark"; document.documentElement.dataset.theme = nxt; localStorage.setItem("atlas-theme", nxt);
    };
  }

  function navHeight() { document.documentElement.style.setProperty("--navh", document.querySelector(".nav").offsetHeight + "px"); }
  window.addEventListener("resize", navHeight);
  window.addEventListener("DOMContentLoaded", async () => {
    navHeight();
    initTheme(); readHash(); DATA = await loadData();
    $("#nprev").onclick = () => step(-1); $("#nnext").onclick = () => step(1);
    $("#anchored input").onchange = ev => { STATE.a = ev.target.checked; update(); };
    for (const b of document.querySelectorAll(".tabs button")) {
      b.onclick = () => { STATE.t = b.dataset.tab; update(); };
      b.onkeydown = ev => { const L = [...document.querySelectorAll(".tabs button")], i = L.indexOf(b);
        if (ev.key === "ArrowRight" || ev.key === "ArrowLeft") { const j = (i + (ev.key === "ArrowRight" ? 1 : L.length - 1)) % L.length; L[j].focus(); L[j].click(); } };
    }
    window.addEventListener("hashchange", () => {   // plain anchors (e.g. #sources) are not app states
      if (location.hash.length > 1 && location.hash.indexOf("=") < 0 && location.hash !== "#home") return;
      readHash(); update(); });
    update();
  });
})();
