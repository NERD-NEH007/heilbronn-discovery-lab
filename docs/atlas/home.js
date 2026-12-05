/* Heilbronn Atlas landing page (v2). Classic script; uses window.HG and window.ATLAS.
   One card per proved and published value in data/atlas.json: the problem, a small drawing of the optimal
   configuration (smallest triangles shaded), the value from the data file, and the paper's DOI. Every number shown here
   is read from the data file; nothing is computed except the drawing (floating point). A card opens the View. */
(function () {
  "use strict";
  const ORDER = { triangle: 0, anchored: 1, square: 2, disk: 3, hull: 4 };
  const GROUP = { triangle: "Triangle", anchored: "Triangle, anchored", square: "Unit square", disk: "Unit disk",
    hull: "Own convex hull" };
  const group = e => (e.container === "triangle" && e.corners_in_set ? "anchored" : e.container);

  function shortDecimal(e) {                     // the data file's decimal, cut (never rounded) to 10 places
    const d = String(e.value.decimal), i = d.indexOf(".");
    return i < 0 ? d : d.slice(0, i + 11) + "…";
  }
  function mini(e, svg) {                        // small drawing, same frame as the View
    const el = ATLAS.el, v = ATLAS.baseView(e);
    if (!v.P0.length) return;
    const P = v.handles ? v.P0.map(HG.affineFrom(v.ref, v.handles)) : v.P0;
    const g = el("g", { transform: "scale(1,-1)" }, svg);
    if (v.shape === "frame") el("polygon", { points: v.handles.map(p => p.join(",")).join(" "), class: "container" }, g);
    if (v.shape === "square") el("rect", { x: -0.9, y: -0.9, width: 1.8, height: 1.8, class: "container" }, g);
    if (v.shape === "disk") el("circle", { cx: 0, cy: 0, r: 0.95, class: "container" }, g);
    const H = HG.hull(P), Hs = new Set(H);
    if (v.shape === "hull") el("polygon", { points: H.map(i => P[i].join(",")).join(" "), class: "container" }, g);
    e.ties.forEach((t, k) => el("polygon", { points: t.map(i => P[i].join(",")).join(" "), class: "tie",
      style: "animation-delay:" + (-0.23 * k).toFixed(2) + "s" }, g));
    P.forEach((p, i) => el("circle", { cx: p[0], cy: p[1], r: 0.045, class: "pt" + (Hs.has(i) ? "" : " int") }, g));
  }

  function render() {
    const box = ATLAS.$("#home"); box.textContent = "";
    const E = ATLAS.entries().filter(e => e.points && !e.sandbox_only)
      .sort((a, b) => ORDER[group(a)] - ORDER[group(b)] || a.n - b.n);
    const add = (parent, tag, cls, text) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; parent.appendChild(x); return x; };
    const hero = add(box, "div", "hero");
    add(hero, "h1", null, "Proved optimal configurations for Heilbronn's triangle problem");
    add(hero, "p", "lede", "Place n points in a region so that the smallest triangle they form is as large as possible. "
      + "Each card below is a value that is proved and published, drawn with its optimal configuration; "
      + "the shaded triangles are the ones that tie for smallest at the optimum.");
    const groups = [...new Set(E.map(group))];
    const stats = add(hero, "p", "stats");
    for (const [num, lab] of [[E.length, "proved values"], [groups.length, "problems"], [new Set(E.map(e => e.doi)).size, "papers"]]) {
      const s = add(stats, "span", "stat"); add(s, "b", null, String(num)); s.appendChild(document.createTextNode(" " + lab));
    }
    const grid = add(box, "div", "cards");
    E.forEach((e, k) => {
      const a = add(grid, "a", "rcard");
      a.href = "#c=" + e.container + "&n=" + e.n + "&a=" + (e.corners_in_set ? "1" : "0") + "&t=view&f=exact";
      a.style.animationDelay = (0.035 * k).toFixed(3) + "s";
      a.setAttribute("aria-label", ATLAS.titleOf(e) + ": " + e.status + ", value " + shortDecimal(e) + ". Open the View.");
      const top = add(a, "div", "rtop");
      add(top, "span", "rgroup", GROUP[group(e)]);
      add(top, "span", "rn", "n = " + e.n);
      const svg = document.createElementNS(ATLAS.NS, "svg");
      svg.setAttribute("viewBox", "-1.05 -1.05 2.1 2.1"); svg.setAttribute("class", "stage mini"); svg.setAttribute("aria-hidden", "true");
      a.appendChild(svg); mini(e, svg);
      add(a, "div", "rval mono", shortDecimal(e));
      add(a, "div", "rexact", e.value.text);
      const st = add(a, "div", "rstatus");
      add(st, "span", "mk"); st.appendChild(document.createTextNode(e.status));
      add(a, "div", "rdoi mono", "doi:" + e.doi);
    });
    add(box, "p", "small homefoot", "Values for the triangle are areas relative to the triangle; for the unit square and "
      + "the unit disk, plain areas; for the own convex hull, relative to the hull of the points. The drawings use "
      + "floating point; the exact values and the proofs are in the papers.");
  }
  // ---- proof map (v2 step 4): one tile per case of the published proof, labeled with what closed it ------------------
  const KIND = { computer: "computer-assisted", pen: "by hand", cited: "cited result", optimum: "the optimum" };
  function renderMap() {
    const e = ATLAS.current(), box = ATLAS.$("#panel-map"); box.textContent = "";
    if (!e) return;
    const add = (parent, tag, cls, text) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; parent.appendChild(x); return x; };
    add(box, "h2", null, "Proof map: " + ATLAS.titleOf(e));
    const pdf = document.createElement("a"); pdf.href = "https://doi.org/" + e.doi; pdf.textContent = "the paper (doi:" + e.doi + ")";
    if (!e.proof_map) {
      const p = add(box, "p", "small", "The published paper for this value does not split its proof into counted cases, so there is no map here. The proof is in ");
      p.appendChild(pdf); p.appendChild(document.createTextNode("."));
      return;
    }
    const passes = e.id === "anchored-9";          // v2.2: V9's table lists passes of one computation, not separate cases
    const p = add(box, "p", "small", passes
      ? "The computation runs in " + e.proof_map.length + " parts, as tabulated in "
      : "The proof splits into " + e.proof_map.length + " cases, every one closed in ");
    p.appendChild(pdf); p.appendChild(document.createTextNode(passes
      ? "; every root is closed exactly once. Choose a tile to read what the paper says."
      : ". Choose a tile to read what the paper says."));
    const leg = add(box, "div", "maplegend small");
    for (const k of ["computer", "pen", "cited", "optimum"]) if (e.proof_map.some(t => t.kind === k)) {
      const s = add(leg, "span", "mk " + k); s.setAttribute("aria-hidden", "true"); leg.appendChild(document.createTextNode(KIND[k] + "  "));
    }
    const grid = add(box, "div", "tiles");
    const detail = add(box, "div", "tiledetail");
    e.proof_map.forEach((t, k) => {
      const b = add(grid, "button", "tile " + t.kind);
      b.type = "button"; b.style.animationDelay = (0.05 * k).toFixed(2) + "s";
      add(b, "span", "tcase", t.case);
      add(b, "span", "thead", t.head);
      add(b, "span", "tkind", KIND[t.kind]);
      b.setAttribute("aria-pressed", "false");
      b.onclick = () => {
        for (const x of grid.children) x.setAttribute("aria-pressed", String(x === b));
        detail.textContent = "";
        add(detail, "h3", null, t.case + ": " + KIND[t.kind]);
        for (const q of t.quotes) add(detail, "blockquote", "note", q);
        const s = add(detail, "p", "small", "Source: " + t.where + ", ");
        const a = document.createElement("a"); a.href = "https://doi.org/" + e.doi; a.textContent = "doi:" + e.doi; s.appendChild(a);
      };
    });
    const first = e.proof_map.findIndex(t => t.kind === "optimum");
    grid.children[first >= 0 ? first : 0].click();
  }
  window.HOME = { render: render };
  window.PROOFMAP = { render: renderMap };
})();
