"use strict";
/* Posters, the close-up viewer, the list of results, the open doors. */
{
  const FAM = { anchored: "Three corners fixed", triangle: "Triangle", square: "Square", disk: "Circle", hull: "No border" }, KIND = { pen: "Pen and paper", "computer-assisted": "Computer, rigorous arithmetic", lean: "Checked by Lean" }, KC = { pen: "pen", "computer-assisted": "", lean: "lean" };
  const tone = { anchored: "p0", triangle: "p1", disk: "p2", square: "p3", hull: "p4" }, order = ["triangle", "disk", "square", "hull", "anchored"], all = [...DATA.points].sort((a, b) => order.indexOf(a.container) - order.indexOf(b.container) || a.n - b.n);
  let fam = "";
  const chips = (host, map, get, set) => { const draw = () => { host.innerHTML = Object.entries({ "": "All", ...map }).map(([k, v]) => `<button class="chip" type="button" data-k="${k}" aria-pressed="${k === get()}">${esc(v)}</button>`).join(""); }; host.onclick = e => { const b = e.target.closest("[data-k]"); if (b) { set(b.dataset.k); draw(); host.querySelector(`[data-k="${b.dataset.k}"]`).focus(); } }; draw(); };
  const wall = () => { $("#posters").innerHTML = all.filter(e => !fam || e.container === fam).map(e => `<button class="poster ${tone[e.container]}" type="button" data-id="${e.id}">${picture(e, e.n > 9 ? 14 : 17)}<b>${esc(FAM[e.container])}, ${e.n} dots</b><span>Smallest triangle: ${(100 * +e.share).toFixed(2)}% of the ${e.container === "hull" ? "outline" : "shape"}</span></button>`).join(""); };
  chips($("#filters"), FAM, () => fam, k => { fam = k; wall(); }); wall();

  const V = $("#viewer"), vb = new Board($("#vboard"), { still: true, near: .004 }); let step = -1, cur;
  function show(e) {
    cur = e; step = -1; vb.o.color = null; vb.load(screenPts(e), e.container, e.container === "anchored" ? [0, 1, 2] : [], false);
    $("#vinfo").innerHTML = `<h3 id="vtitle">${esc(FAM[e.container])}, ${e.n} dots</h3><p class="big">${e.ties.length} triangles tie for smallest</p><p>Each covers ${(100 * +e.share).toFixed(4)}% of the ${e.container === "hull" ? "outline the dots stretch out" : "shape"}. No arrangement does better.</p><div class="tools"><button class="btn solid" id="vstep" type="button">Show them one by one</button>${window.hasLevel?.(e.id) ? `<button class="btn" id="vplay" type="button">Play this one</button>` : ""}</div><details><summary>The actual math</summary><p>${esc(e.exact)}</p><p>Proof: ${esc(KIND[e.status].toLowerCase())}. ${esc(e.unique || "")}</p>${e.found_by ? `<p>Arrangement: ${esc(e.found_by)}.</p>` : ""}<p class="src">Source: ${esc(e.title)}, ${doi(e.doi)}</p></details>`;
    $("#vstep").onclick = () => { step = (step + 1) % e.ties.length; const k = e.ties[step].join(); vb.o.color = t => t.join() === k ? PINK : "#dfe3fb"; vb.draw(); $("#vstep").textContent = `${step + 1} of ${e.ties.length}: next`; };
    const p = $("#vplay"); if (p) p.onclick = () => { try { history.replaceState(null, ""); } catch { } V.close(); playLevel(e.id); }; if (!V.open) { V.showModal(); try { history.scrollRestoration = "manual"; history.pushState({ poster: 1 }, ""); } catch { } }
  }
  $("#posters").onclick = e => { const b = e.target.closest("[data-id]"); if (b) show(all.find(x => x.id === b.dataset.id)); };
  V.addEventListener("close", () => { if (history.state?.poster) history.back(); }); addEventListener("popstate", () => { if (V.open) V.close(); setTimeout(() => { history.scrollRestoration = "auto"; }, 300); }); // Back closes the poster
  $("#vclose").onclick = () => V.close(); V.onclick = e => { if (e.target === V) V.close(); };

  let kind = "", whole = false; const SAME = { dot: "point", dots: "point", dice: "die", ball: ["ball", "sphere"], balls: ["ball", "sphere"], ...Object.fromEntries("three four five six seven eight nine ten eleven twelve thirteen".split(" ").map((w, i) => [String(i + 3), [w, String(i + 3)]])) }; const words = r => (r.title + " " + r.plain + " " + (r.exact || "") + " " + (r.topic || "") + " " + r.kinds.map(k => KIND[k]).join(" ")).toLowerCase();
  const list = () => { $("#more").textContent = `Show all ${DATA.results.length} results`; $("#more").hidden = whole || !!kind || !!$("#find").value.trim(); const q = $("#find").value.toLowerCase().trim().split(/\s+/).filter(Boolean).map(t => SAME[t] || t), R = DATA.results.filter(r => (!kind || r.kinds.includes(kind)) && q.every(t => [].concat(t).some(z => words(r).includes(z)))); $("#results").innerHTML = R.length ? (whole || q.length || kind ? R : R.slice(0, 9)).map(r => `<article class="result">${r.kinds.map(k => `<div class="kind ${KC[k]}">${esc(KIND[k])}</div>`).join("")}<h3>${esc(r.title)}</h3><p>${esc(r.plain)}</p>${r.exact ? `<p class="exact">${esc(r.exact)}</p>` : ""}${doi(r.doi)}</article>`).join("") : `<p>Nothing matches that. Try a shape, like “circle”, or a number of points.</p>`; };
  $("#more").onclick = () => { whole = true; list(); };
  chips($("#kinds"), KIND, () => kind, k => { kind = k; list(); }); $("#find").oninput = list; list();

  $("#doors").innerHTML = DATA.open.map((o, i) => `<details class="door" ${i > 3 ? "hidden" : ""}><summary><svg viewBox="0 0 42 58" aria-hidden="true"><rect x="3" y="3" width="36" height="52" rx="4" fill="#ffd400"/><circle cx="30" cy="30" r="4" fill="#10163a"/></svg><span>${esc(o.q)}</span></summary><p>${esc(o.known)}</p></details>`).join("");
  $("#moredoors").onclick = e => { $$("#doors .door").forEach(d => d.hidden = false); e.currentTarget.hidden = true; };
  $("#again").onclick = () => $("#play").scrollIntoView();
  buildNav();
  if (/^#[a-z]+$/.test(location.hash) && location.hash !== "#play") $(location.hash)?.scrollIntoView();
}
