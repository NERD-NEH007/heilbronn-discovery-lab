/* Heilbronn Atlas Export (v1, step 3). Classic script; uses window.ATLAS (and window.SANDBOX for the Sandbox points).
   Everything is made in the browser from the loaded data file; nothing is sent anywhere. */
(function () {
  "use strict";

  function download(name, text, type) {
    const url = URL.createObjectURL(new Blob([text], { type: type }));
    const a = document.createElement("a"); a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  async function copy(text, btn) {
    const old = btn.textContent;
    try { await navigator.clipboard.writeText(text); btn.textContent = "Copied"; }
    catch (e) { btn.textContent = "Copy failed (select the text below)"; }
    setTimeout(() => { btn.textContent = old; }, 1500);
  }
  function entryJSON(e) {
    const keep = ["id", "container", "container_shape", "n", "corners_in_set", "value", "status", "statement", "points",
      "points_note", "ties", "doi", "concept_doi", "source", "data_source"];
    const o = {};
    for (const k of keep) if (e[k] !== undefined) o[k] = e[k];
    o.note = "Exact data as stored in the Heilbronn Atlas data file data/atlas.json (sha256 " + document.body.dataset.pin +
      "). The proof is in the paper at doi:" + e.doi + ".";
    return JSON.stringify(o, null, 1) + "\n";
  }
  function pointsText(e) {
    if (!e.points) return "";
    return "# " + ATLAS.titleOf(e) + " (exact coordinates; paper doi:" + e.doi + ")\n" +
      e.points.map(p => p[0] + " " + p[1]).join("\n") + "\n";
  }
  function sandboxText(e) {
    const P = window.SANDBOX ? window.SANDBOX.points() : [];
    if (!P.length) return "";
    const v = window.SANDBOX.value();
    return "# Sandbox points for " + ATLAS.titleOf(e) + " (display coordinates, floating point; value " + v.v.toFixed(12) + ")\n" +
      P.map(p => p[0].toFixed(12) + " " + p[1].toFixed(12)).join("\n") + "\n";
  }
  function svgText() {
    const svg = ATLAS.$("#stage").cloneNode(true);
    svg.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    const st = document.createElementNS("http://www.w3.org/2000/svg", "style");
    st.textContent = ".container{fill:none;stroke:#222;stroke-width:.008}.hull{fill:none;stroke:#555;stroke-width:.006}" +
      ".tie{fill:rgba(200,40,40,.12);stroke:rgba(200,40,40,.7);stroke-width:.004}.pt,.handle{fill:#1d3fa6}.pt.int{fill:#c0392b}";
    svg.insertBefore(st, svg.firstChild);
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg) + "\n";
  }
  function trianglesCSV(e) {                // exact areas from the Verify module (BigInt), as decimals
    const C = e.points.map(p => [VERIFY.parse(p[0]), VERIFY.parse(p[1])]);
    const tie = new Set(e.ties.map(t => t.join(",")));
    const P = e.points.map(p => [HG.num(p[0]), HG.num(p[1])]);
    const rows = ["i,j,k,doubled_area_float,tie"];
    for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) for (let k = j + 1; k < P.length; k++)
      rows.push([i, j, k, Math.abs(HG.det(P[i], P[j], P[k])).toPrecision(17), tie.has([i, j, k].join(",")) ? 1 : 0].join(","));
    return "# " + ATLAS.titleOf(e) + ": every triangle of the stored points (floating point; tie = smallest in the data file; "
      + "exact check in the Verify tab). Coordinates exact: " + (C.every(p => !p[0].dec && !p[1].dec) ? "fractions" : "decimal strings") + "\n" + rows.join("\n") + "\n";
  }
  function png(name) {
    const img = new Image(), url = URL.createObjectURL(new Blob([svgText()], { type: "image/svg+xml" }));
    img.onload = () => { const c = document.createElement("canvas"); c.width = c.height = 1200; const g = c.getContext("2d");
      g.fillStyle = "#fff"; g.fillRect(0, 0, 1200, 1200); g.drawImage(img, 0, 0, 1200, 1200); URL.revokeObjectURL(url);
      c.toBlob(b => { const u = URL.createObjectURL(b), a = document.createElement("a"); a.href = u; a.download = name;
        document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(u), 1000); }, "image/png"); };
    img.src = url;
  }
  function citation(e) {
    return "E. Hendren, Zenodo, 2026, doi:" + e.doi + ", https://doi.org/" + e.doi;
  }

  function render() {
    const e = ATLAS.current(), box = ATLAS.$("#panel-export"); box.textContent = "";
    if (!e) return;
    const add = (tag, cls, text) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; box.appendChild(x); return x; };
    add("h2", null, "Export: " + ATLAS.titleOf(e));
    add("p", "small", "Files are made in your browser from the data shown here; nothing is uploaded.");
    const row = add("div", "row");
    const btn = (label, fn, dis) => { const b = document.createElement("button"); b.className = "btn"; b.textContent = label; b.onclick = () => fn(b); b.disabled = !!dis; row.appendChild(b); return b; };
    btn("Data (JSON)", () => download(e.id + ".json", entryJSON(e), "application/json"));
    btn("Exact points (text)", () => download(e.id + "-points.txt", pointsText(e), "text/plain"), !e.points);
    btn("Picture (SVG)", () => download(e.id + ".svg", svgText(), "image/svg+xml"));
    btn("Picture (PNG)", () => png(e.id + ".png"));
    btn("All triangles (CSV)", () => download(e.id + "-triangles.csv", trianglesCSV(e), "text/csv"), !e.points);
    btn("Sandbox points", () => download(e.id + "-sandbox.txt", sandboxText(e), "text/plain"), !(window.SANDBOX && window.SANDBOX.points().length));
    if (e.value && e.value.exact_tex) {
      add("h2", null, "The value in LaTeX");
      const lt = add("p", "mono small", e.value.exact_tex); lt.style.overflowWrap = "anywhere";
      const r3 = add("div", "row"); const lb = document.createElement("button"); lb.className = "btn"; lb.textContent = "Copy LaTeX";
      lb.onclick = () => copy(lt.textContent, lb); r3.appendChild(lb);
    }
    add("h2", null, "Cite the paper");
    const c = add("p", "mono small", citation(e)); c.style.overflowWrap = "anywhere";
    const r2 = add("div", "row");
    const cb = document.createElement("button"); cb.className = "btn"; cb.textContent = "Copy citation"; cb.onclick = () => copy(c.textContent, cb); r2.appendChild(cb);
    if (e.points) {
      add("h2", null, "Exact points");
      const pre = add("pre", "mono small", pointsText(e));
      pre.style.cssText = "max-height:12em;overflow:auto;white-space:pre;border:1px solid var(--line);padding:6px;border-radius:6px";
      pre.tabIndex = 0; pre.setAttribute("aria-label", "Exact coordinates");
    } else add("p", "small", "No configuration is proved optimal here, so there are no exact points to export.");
    add("p", "small", "The picture is the configuration as drawn on the stage. Drawings use floating point; the exact data and the proofs are in the papers.");
  }

  window.EXPORT = { render: render };
})();
