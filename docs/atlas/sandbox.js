/* Heilbronn Atlas Sandbox (v2: score, best so far, unlocking steps; v1 step 3). Classic script; uses window.HG and window.ATLAS.
   Works in display coordinates: the triangle and own-hull problems are affine-invariant, and the square and disk values
   are normalized by the drawn container. Everything here is floating point; "climb" is a numerical local search. */
(function () {
  "use strict";
  const FRAME = [[-0.95, -0.62], [0.95, -0.62], [0, 1.02]];   // the drawn triangle (an affine image of the paper's)
  let SB = { key: null, P: [], sel: 0, running: false, best: {} };

  function container(e) { return e.container; }
  function inside(e, p) {
    if (e.container === "triangle") return [0, 1, 2].every(i => HG.det(FRAME[i], FRAME[(i + 1) % 3], p) >= 0);
    if (e.container === "square") return Math.abs(p[0]) <= 0.9 && Math.abs(p[1]) <= 0.9;
    if (e.container === "disk") return Math.hypot(p[0], p[1]) <= 0.95;
    return Math.abs(p[0]) <= 1.05 && Math.abs(p[1]) <= 1.05;     // own hull: free, kept on screen
  }
  function value(e, P) {
    if (P.length < 3) return { v: 0, tri: null };
    const mt = HG.minTriangle(P);
    if (e.container === "triangle") return { v: mt.m / Math.abs(HG.det(...FRAME)), tri: mt.tri };
    if (e.container === "square") return { v: mt.m / 2 / (1.8 * 1.8), tri: mt.tri };
    if (e.container === "disk") return { v: mt.m / 2 / (0.95 * 0.95), tri: mt.tri };
    const H = HG.hull(P); return { v: mt.m / HG.area2(P, H), tri: mt.tri, h: H.length };
  }
  function target(e) { return parseFloat(e.sandbox_only ? e.value.decimal : e.value.decimal); }
  function startPoints(e) {
    const V = ATLAS.view();
    if (e.points && V && V.P0.length) {
      if (e.container === "triangle") { const f = HG.affineFrom([[0, 0], [1, 0], [0, 1]], FRAME); return e.points.map(p => f([HG.num(p[0]), HG.num(p[1])])); }
      return ATLAS.displayPoints().map(p => p.slice());
    }
    return randomPoints(e);
  }
  // Anchored problems (corners in the set): points 0, 1, 2 are the corners of the triangle and never move (v2.2 fix).
  const pinned = (e, i) => !!e.corners_in_set && i < 3;
  function randomPoints(e) {
    const P = e.corners_in_set ? FRAME.map(p => p.slice()) : [];
    while (P.length < e.n) { const p = [Math.random() * 1.8 - 0.9, Math.random() * 1.8 - 0.9]; if (inside(e, p)) P.push(p); }
    return P;
  }

  // ---- shareable URL: p=x1,y1;x2,y2;... (display frame, 5 decimals) ----------------------------------------------
  function encode(P) { return P.map(p => p[0].toFixed(5) + "," + p[1].toFixed(5)).join(";"); }
  function fromURL(e) {
    const s = ATLAS.state().p; if (!s) return null;
    const P = s.split(";").map(t => t.split(",").map(Number));
    if (P.length !== e.n || P.some(p => p.length !== 2 || !p.every(Number.isFinite) || !inside(e, p))) return null;
    if (e.corners_in_set && [0, 1, 2].some(i => Math.abs(P[i][0] - FRAME[i][0]) > 1e-4 || Math.abs(P[i][1] - FRAME[i][1]) > 1e-4)) return null;
    return P;
  }

  // ---- drawing -------------------------------------------------------------------------------------------------
  function render() {
    const e = ATLAS.current(), $ = ATLAS.$, el = ATLAS.el;
    const key = e.id;
    if (SB.key !== key) { SB.key = key; SB.P = fromURL(e) || randomPoints(e); SB.sel = 0; SB.atOpt = false; }   // the game starts from a random placement
    ATLAS.state().p = encode(SB.P); ATLAS.writeHash();
    const svg = $("#stage"); svg.textContent = "";
    const g = el("g", { transform: "scale(1,-1)" }, svg);
    if (e.container === "triangle") el("polygon", { points: FRAME.map(p => p.join(",")).join(" "), class: "container" }, g);
    if (e.container === "square") el("rect", { x: -0.9, y: -0.9, width: 1.8, height: 1.8, class: "container" }, g);
    if (e.container === "disk") el("circle", { cx: 0, cy: 0, r: 0.95, class: "container" }, g);
    const P = SB.P, val = value(e, P), H = HG.hull(P);
    el("polygon", { points: H.map(i => P[i].join(",")).join(" "), class: "hull" }, g);
    if (val.tri) el("polygon", { points: val.tri.map(i => P[i].join(",")).join(" "), class: "tie", style: "stroke-width:.008" }, g);
    P.forEach((p, i) => {
      if (pinned(e, i)) { el("circle", { cx: p[0], cy: p[1], r: 0.03, class: "pt" }, g); return; }   // fixed corner
      const c = el("circle", { cx: p[0], cy: p[1], r: 0.03, class: "handle", tabindex: 0, role: "slider",
        "aria-label": "Point " + (i + 1) + " of " + P.length + ": drag or use arrow keys" }, g);
      c.addEventListener("pointerdown", ev => drag(ev, i));
      c.addEventListener("keydown", ev => key2(ev, i));
      c.addEventListener("focus", () => { SB.sel = i; });
    });
    ATLAS.legend([["tie", "Your smallest triangle"], ["hdl", "Point (drag)"]].concat(e.corners_in_set ? [["pt", "Corner (fixed)"]] : [])
      .concat([["hullline", "Convex hull"]]));
    ATLAS.$("#live").textContent = "Sandbox (floating point): your value " + val.v.toFixed(10) + ", hull " + H.length + " vertices";
    panel(e, val, H.length);
  }
  function toUser(ev) {
    const svg = ATLAS.$("#stage"), pt = svg.createSVGPoint(); pt.x = ev.clientX; pt.y = ev.clientY;
    const q = pt.matrixTransform(svg.getScreenCTM().inverse()); return [q.x, -q.y];
  }
  function drag(ev, i) {
    ev.preventDefault(); const svg = ATLAS.$("#stage"), e = ATLAS.current(); if (pinned(e, i)) return; svg.setPointerCapture(ev.pointerId);
    const mv = e2 => { const p = toUser(e2); if (inside(e, p)) { SB.P[i] = p; SB.atOpt = false; render(); } };
    const up = () => { svg.removeEventListener("pointermove", mv); svg.removeEventListener("pointerup", up); };
    svg.addEventListener("pointermove", mv); svg.addEventListener("pointerup", up);
  }
  function key2(ev, i) {
    const d = ev.shiftKey ? 0.003 : 0.02, e = ATLAS.current();
    const m = { ArrowLeft: [-d, 0], ArrowRight: [d, 0], ArrowUp: [0, d], ArrowDown: [0, -d] }[ev.key];
    if (!m || pinned(e, i)) return; ev.preventDefault();
    const p = [SB.P[i][0] + m[0], SB.P[i][1] + m[1]]; if (inside(e, p)) { SB.P[i] = p; SB.atOpt = false; }
    render(); const h = document.querySelectorAll("#stage .handle")[i]; if (h) h.focus();
  }

  // ---- panel ---------------------------------------------------------------------------------------------------
  // ---- panel (v2: a game) ----------------------------------------------------------------------------------------
  // Score = your value / the proved optimum (floating point). "Best so far" is kept per problem in this browser only.
  // The "why you can't win" steps light up one by one as the score passes 50 %, 72.5 %, 84.9 %, ... of the optimum; the
  // step for your current hull size (own hull, disk 10) is marked. Every statement shown is quoted from the data file.
  const THR = k => 1 - 0.5 * Math.pow(0.55, k);
  function loadBest(id) { try { return JSON.parse(localStorage.getItem("atlas-best-" + id)) || null; } catch (x) { return null; } }
  function saveBest(id, b) { try { localStorage.setItem("atlas-best-" + id, JSON.stringify(b)); } catch (x) { /* private mode */ } }
  function steps(e) {                            // [{label, text, where, doi, h:[...]}]
    if (e.why && e.why.length && e.why[0].step != null) {     // v2.2: steps of the proof in order (anchored V9)
      return e.why.slice().sort((a, b) => a.step - b.step).map(w => ({ label: w.label, where: w.where, doi: w.doi,
        text: (w.text || "").replace(/<[^>]*>/g, "") }));
    }
    if (e.why && e.why.length) {
      const W = e.why.slice().sort((a, b) => a.h - b.h), out = [];
      for (const w of W) {
        const last = out[out.length - 1];
        if (last && last.text === w.text && last.h[last.h.length - 1] === w.h - 1) { last.h.push(w.h); continue; }
        out.push({ h: [w.h], text: (w.text || "").replace(/<[^>]*>/g, ""), where: w.where, doi: w.doi });
      }
      out.forEach(r => { r.label = "Hull size " + (r.h.length > 1 ? r.h[0] + "–" + r.h[r.h.length - 1] : r.h[0]); });
      return out;
    }
    if (e.sandbox_only || !e.ties) return [];   // A-1: an upper bound is never called the proved optimum
    return [
      { label: "Step 1", text: "Every placement has a smallest triangle; yours is shaded on the stage." },
      { label: "Step 2", text: "The proved optimum is " + e.value.text + "." },
      { label: "Step 3", text: "The paper proves that no placement does better.", where: "the paper", doi: e.doi },
      { label: "Step 4", text: "At the optimum " + e.ties.length + " smallest triangles tie, and no small move makes all of them "
        + "larger at once, so a climb stalls there." },
    ];
  }
  function panel(e, val, h) {
    const box = ATLAS.$("#panel-sandbox"); box.textContent = "";
    const add = (tag, cls, text, parent) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; (parent || box).appendChild(x); return x; };
    add("h2", null, "Sandbox: " + ATLAS.titleOf(e));
    const T = target(e), frac = Math.max(0, Math.min(1, val.v / T));
    let best = SB.best[e.id] || (SB.best[e.id] = loadBest(e.id));
    let fresh = false;
    if (!SB.atOpt && (!best || val.v > best.v + 1e-12)) { fresh = !!best; best = SB.best[e.id] = { v: val.v, P: SB.P.map(p => p.slice()) }; saveBest(e.id, best); }
    const bfrac = best ? Math.max(0, Math.min(1, best.v / T)) : 0;
    // score bar
    const sc = add("div", "score");
    add("div", "scorehead", null, sc).innerHTML = "";
    const head = sc.firstChild;
    add("span", "scorelab", "Score", head);
    add("span", "scorenum mono", (100 * frac).toFixed(frac > 0.99 ? 4 : 2) + " %", head);
    add("span", "small", " of the proved " + (e.sandbox_only ? "bound" : "optimum"), head);
    const meter = add("div", "meter", null, sc); meter.setAttribute("role", "meter"); meter.setAttribute("aria-valuemin", "0");
    meter.setAttribute("aria-valuemax", String(T)); meter.setAttribute("aria-valuenow", String(val.v));
    meter.setAttribute("aria-label", "Your value as a fraction of the proved " + (e.sandbox_only ? "bound" : "optimum"));
    add("div", "fill", null, meter).style.width = (100 * frac).toFixed(3) + "%";
    const bm = add("div", "bestmark", null, meter); bm.style.left = (100 * bfrac).toFixed(3) + "%"; bm.title = "Best so far";
    for (const t of [0.9, 0.99]) { const k = add("div", "tick", null, meter); k.style.left = (100 * t) + "%"; }
    const bl = add("p", "bestline small" + (fresh ? " flash" : ""));
    bl.textContent = SB.atOpt ? "Showing the proved optimum (not counted as your best)." : (fresh ? "New best! " : "Best so far: ") + (100 * bfrac).toFixed(4) + " % (kept only in this browser).";
    add("p", "small mono pct", "Your value " + val.v.toFixed(10) + "; optimum " + e.value.decimal.slice(0, 14) + "…");
    if (e.note) add("p", "note warn", e.note);
    const row = add("div", "row");
    const btn = (label, fn, cls) => { const b = document.createElement("button"); b.className = "btn" + (cls ? " " + cls : ""); b.textContent = label; b.onclick = () => fn(b); row.appendChild(b); return b; };
    btn("Climb (numerical)", climb, "primary");
    btn("Restore best", () => { SB.P = best.P.map(p => p.slice()); SB.atOpt = false; render(); }).disabled = !best || best.P.length !== e.n;
    btn("Show the optimum", () => { SB.P = startPoints(e); SB.atOpt = true; render(); }).disabled = !!e.sandbox_only;
    btn("Random start", () => { SB.P = randomPoints(e); SB.atOpt = false; render(); });
    btn("Copy link", b => { navigator.clipboard.writeText(location.href).then(() => { b.textContent = "Link copied"; },
      () => { b.textContent = "Copy failed (use the address bar)"; }); setTimeout(() => { b.textContent = "Copy link"; }, 1500); });
    add("p", "small", "Drag the points (or focus one and use the arrow keys) to make your smallest triangle, shaded, as large as "
      + "you can. Climb is a numerical local search; it proves nothing.");
    // why you can't win: the steps light up as you approach the optimum
    const S = steps(e), lit = S.filter((_, k) => frac >= THR(k)).length;
    if (!S.length) { add("p", "small", "This value is a proved upper bound, the best known bound; no configuration is known to reach it, so there are no steps to unlock here."); return; }
    const hh = e.why && e.why.length ? h : null;
    add("h2", null, "Why you can't win (" + lit + " of " + S.length + " unlocked)");
    const ol = add("ol", "ledger");
    S.forEach((r, k) => {
      const on = k < lit, here = hh != null && r.h && r.h.indexOf(hh) >= 0;
      const li = add("li", (on ? "on" : "off") + (here ? " here" : ""), null, ol);
      add("div", "lhead", r.label + (here ? " · your hull" : ""), li);
      if (on) {
        add("div", "ltext", r.text, li);
        if (r.doi) { const a = add("a", "small", (r.where || "the paper") + " (doi:" + r.doi + ")", li); a.href = "https://doi.org/" + r.doi; }
      } else add("div", "ltext small", "Reach " + (100 * THR(k)).toFixed(1) + " % to reveal.", li);
    });
    if (e.id === "hull-10" && lit) add("p", "small", "Here q = 51993071/10⁹, a rational number just below ρ.");
    if (e.id === "hull-9" && lit) add("p", "small", "Here q = 256259/(4·10⁶) = 0.06406475, and α′ is the ratio of the "
      + "certificate's exact witness, just below α (Section 2 of the paper).");
    if (e.id === "hull-11" && lit) add("p", "small", "Here q = 4255319/10⁸, a rational number just below 2/47.");
    if (frac >= 0.999999 && !e.sandbox_only) add("p", "note win", "You matched the proved optimum to six digits. That is the ceiling: the paper "
      + "proves no placement does better.");
  }

  // ---- climb (numerical) -----------------------------------------------------------------------------------------
  function climb() {
    if (SB.running) return; SB.running = true; SB.atOpt = false;
    const e = ATLAS.current(); let best = value(e, SB.P).v, step = 0.05, it = 0;
    function burst() {
      // v2.2: stop when the reader has left this Sandbox (another problem, tab or the landing page)
      if (ATLAS.current() !== e || SB.key !== e.id || !/(^|[#&])t=sandbox(&|$)/.test(location.hash)) { SB.running = false; return; }
      for (let k = 0; k < 400; k++) {
        const i = Math.floor(Math.random() * SB.P.length), old = SB.P[i];
        if (pinned(e, i)) continue;
        const p = [old[0] + (Math.random() * 2 - 1) * step, old[1] + (Math.random() * 2 - 1) * step];
        if (!inside(e, p)) continue;
        SB.P[i] = p; const v = value(e, SB.P).v;
        if (v > best) best = v; else SB.P[i] = old;
      }
      step *= 0.85; it++; render();
      if (it < 25 && step > 1e-6) requestAnimationFrame(burst); else SB.running = false;
    }
    requestAnimationFrame(burst);
  }

  window.SANDBOX = { render: render, points: () => (SB.key === (ATLAS.current() || {}).id ? SB.P : []), value: () => value(ATLAS.current(), SB.P) };
})();
