"use strict";
/* Room 1: the game. The best score of every level is a proved value. */
{
  const NAME = { anchored: "Triangle, three corners fixed", triangle: "Triangle", square: "Square", disk: "Circle", hull: "No border" };
  const free = e => e.container === "anchored" ? e.n - 3 : e.n;
  const order = { anchored: 0, disk: 1, square: 2, triangle: 3, hull: 4 };
  const LV = DATA.points.filter(e => e.level !== false).sort((a, b) => order[a.container] - order[b.container] || a.n - b.n);
  const medals = store.get("medals", {}); let cur = null, best = 1, run = 0, mode = "", helped = false, wonNow = false;

  const board = new Board($("#board"), { label: "Drag the dots", change: b => paint(b), grab: () => halt(), drop: () => check() });
  const ratio = b => Math.min(1, b.L.score / best);

  function paint(b) {
    if (!cur) return; const r = ratio(b), p = 100 * r; $("#pct").textContent = p >= 99.95 ? "100" : p >= 99 ? p.toFixed(1) : Math.floor(p);
    $("#meter span").style.transform = `scaleX(${r})`; $("#meter").setAttribute("aria-label", `Your score: ${p.toFixed(1)} percent of the best possible`);
    $("#pctsay").textContent = r >= .9995 ? "It can't get any bigger. Ever." : r >= .97 ? "So close. A nudge will do it." : r >= .9 ? "Nice. Now it gets hard." : r >= .5 ? "Not bad. Give the red one more room." : r > .02 ? "One triangle is getting squashed." : "Three dots in a line: no triangle at all!";
    if (b.held != null) Snd.hum(r);
  }
  function medal(id) { const m = medals[id] || 0; return m ? `<svg class="medal" viewBox="0 0 26 26"><circle cx="13" cy="13" r="12" fill="${["", "#ff9a3d", "#b9c2ee", "#ffd400"][m]}" stroke="${INK}" stroke-width="2"/><path d="M7 17h12L13 7z" fill="${INK}"/></svg><span class="sr">${["", "Bronze", "Silver", "Gold"][m]} medal</span>` : ""; }
  function check() {
    const r = ratio(board), m = r >= .995 ? 3 : r >= .97 ? 2 : r >= .9 ? 1 : 0;
    if (m > (medals[cur.id] || 0)) { medals[cur.id] = m; store.set("medals", medals); levels(); if (m < 3) { toast(m === 2 ? "Silver! You passed 97%." : "Bronze! You passed 90%."); Snd.note(784, .3); } }
    if (m === 3 && !wonNow) { wonNow = true; win(); }
  }
  function win() {
    const i = LV.indexOf(cur), nx = LV[i + 1], w = $("#win"); confetti(); Snd.chord();
    w.innerHTML = `<b>${helped ? "There it is: the winner." : ratio(board) >= .9995 ? "You found it!" : "You found it, give or take a hair."}</b><p>This is not a record waiting to be broken. It is <b style="display:inline;font-size:inherit">proved</b> that no arrangement of ${cur.n} dots does better here. ${cur.found_by ? "Arrangement: " + esc(cur.found_by) + "." : ""}</p><div class="tools">${nx ? `<button class="btn solid" id="winnext" type="button">Next level</button>` : ""}<button class="btn" id="winclose" type="button">Admire it</button></div>`;
    w.hidden = false; $("#winclose").onclick = () => { w.hidden = true; }; if (nx) $("#winnext").onclick = () => open(nx);
  }
  function scatter(e) { const S = SHAPES[e.container], P = screenPts(e), fx = e.container === "anchored" ? [0, 1, 2] : []; for (let t = 0; t < 60; t++) { const Q = P.map((p, i) => fx.includes(i) ? p : S.clamp([500 + (Math.random() - .5) * 640, 520 + (Math.random() - .5) * 560])); const r = look(Q, e.container, G.triples(e.n)).score / best; if (r > .04 && r < .6) return Q; } return P.map((p, i) => fx.includes(i) ? p : S.clamp([p[0] + (Math.random() - .5) * 200, p[1] + (Math.random() - .5) * 200])); }
  function open(e, P) {
    halt(); cur = e; helped = false; wonNow = false; $("#win").hidden = true; const S = screenPts(e); best = look(S, e.container, G.triples(e.n)).score;
    board.o.r = e.n > 9 ? 14 : 17; board.load(P || scatter(e), e.container, e.container === "anchored" ? [0, 1, 2] : []);
    $("#playcap").innerHTML = (e.container === "hull" ? "There is no border here. Your score compares the smallest triangle with the whole shape the dots stretch out." : e.container === "anchored" ? `Three dots are nailed to the corners. You place the other ${free(e) === 1 ? "one" : free(e)}.` : `Place ${e.n} dots anywhere in the ${NAME[e.container].toLowerCase()}.`) + ` Red is your smallest triangle. Pale blue ones are the next smallest.`;
    levels();
  }
  // the answer stays hidden until you have found it
  function thumb(e) { if (medals[e.id] === 3) return picture(e, 26); const box = e.container === "hull" ? "M250 200L760 150L880 520L560 790L180 640Z" : SHAPES[e.container].path; return `<svg viewBox="0 0 1000 900" aria-hidden="true"><path d="${box}" fill="#fff" stroke="${INK}" stroke-width="16" stroke-linejoin="round" ${e.container === "hull" ? 'stroke-dasharray="6 44" stroke-linecap="round"' : ""}/><text x="500" y="${e.container === "anchored" || e.container === "triangle" ? 720 : 575}" text-anchor="middle" font-size="340" font-weight="900" font-family="Gabarito,sans-serif" fill="${BLUE}">${free(e)}</text>${e.container === "anchored" ? TRI.map(p => `<circle cx="${p[0]}" cy="${p[1]}" r="40" fill="${INK}"/>`).join("") : ""}</svg>`; }
  function levels() {
    $("#levels").innerHTML = LV.map((e, i) => `<button class="level" type="button" data-i="${i}" aria-pressed="${e === cur}">${thumb(e)}${e.container === "anchored" ? `Level ${free(e)}` : esc(NAME[e.container])}<small>${e.container === "anchored" ? `${free(e)} ${free(e) === 1 ? "dot" : "dots"} to place` : e.n + " dots"}</small>${medal(e.id)}</button>`).join("");
    const g = Object.values(medals).filter(m => m === 3).length; $("#passport").textContent = g ? `You have beaten ${g} of ${LV.length} levels. This is remembered only on your own device.` : "";
  }
  $("#levels").onclick = e => { const b = e.target.closest("[data-i]"); if (b) { const s = $("#levels").scrollLeft; open(LV[+b.dataset.i]); $("#levels").scrollLeft = s; $(`#levels [data-i="${b.dataset.i}"]`).focus({ preventScroll: true }); } };
  function show(m) { mode = m; $("#settle").textContent = m === "settle" ? "Stop" : "Let it settle"; $("#tries").textContent = m === "tries" ? "Stop" : "Try 50 starts"; }
  function halt() { run = 0; show(""); }

  function settle() {
    if (mode === "settle") { halt(); check(); return; } const id = run = Date.now(); helped = true; show("settle"); const M = Math.ceil(5200 / Math.max(1, cur.n / 8)); let j = 0;
    run01(3000, () => run === id, t => { while (j < t * M) { board.P = climb(board.P, cur.container, board.T, board.fixed, j / M, best * (board.L.box || 1)); j++; } board.draw(); Snd.hum(ratio(board)); }, () => {
      halt(); check(); const r = ratio(board); if (r < .995) toast(`Stuck at ${Math.floor(100 * r)}%. This is a hilltop, but not the highest one. Shake it and try again.`);
    });
  }
  // fifty random starts, worked out quietly; the best one is shown
  $("#tries").onclick = () => {
    if (mode === "tries") { halt(); return; } const id = run = Date.now(), e = cur, K = 50, S = SHAPES[e.container]; helped = true; show("tries"); let k = 0, top = -1, Q = board.P; $("#win").hidden = true;
    (function chunk() {
      if (run !== id) return; const t = performance.now();
      while (k < K && performance.now() - t < 60) { let P = screenPts(e).map((p, i) => board.fixed.has(i) ? p : S.clamp([500 + (Math.random() - .5) * 700, 480 + (Math.random() - .5) * 700])); const M = Math.ceil(5200 / Math.max(1, e.n / 8)), size = best * look(screenPts(e), e.container, board.T).box; for (let j = 0; j < M; j++) P = climb(P, e.container, board.T, board.fixed, j / M, size); const s = look(P, e.container, board.T).score / best; if (s > top) { top = s; Q = P; } k++; }
      $("#pctsay").textContent = `Start ${k} of ${K}. Best so far: ${Math.floor(100 * top)}%`; if (k < K) return void setTimeout(chunk, 0);
      wonNow = false; glide(Q, () => { check(); if (top < .995) toast(`The best of 50 starts reached ${Math.floor(100 * top)}%. Most hilltops are not the highest one. That is why this is hard.`); });
    })();
  };
  function glide(Q, then) { show(""); const A = board.P.map(p => [...p]), id = run = Date.now(); run01(750, () => run === id, t => { const s = t * t * (3 - 2 * t); board.set(A.map((p, i) => [p[0] + s * (Q[i][0] - p[0]), p[1] + s * (Q[i][1] - p[1])])); }, () => { run = 0; then?.(); }); }
  $("#settle").onclick = settle;
  $("#shake").onclick = () => { wonNow = false; helped = false; $("#win").hidden = true; glide(scatter(cur)); };
  $("#best").onclick = () => { helped = true; wonNow = true; glide(screenPts(cur), () => toast(cur.unique_plain || "This is the best possible. The pink triangles all tie.")); };
  $("#share").onclick = async () => {
    const u = location.origin + location.pathname + `#play=${cur.id}~${board.P.map(p => p.map(v => Math.round(v)).join(".")).join("_")}`, text = `I got ${Math.floor(100 * ratio(board))}% of the best possible with ${cur.n} dots. Can you do better?`;
    try { if (navigator.share && matchMedia("(pointer:coarse)").matches) await navigator.share({ title: "The smallest triangle", text, url: u }); else { await navigator.clipboard.writeText(text + " " + u); toast("Copied. Paste it to a friend."); } } catch (x) { if (x.name !== "AbortError") { history.replaceState(null, "", u); toast("Copy the link from the address bar. It holds your arrangement."); } }
  };
  if (window.self !== window.top) $("#share").hidden = true; // inside another page a link would not lead back here
  window.playLevel = id => { const e = LV.find(x => x.id === id); if (e) { open(e); $("#play").scrollIntoView(); } };
  window.hasLevel = id => LV.some(x => x.id === id);

  const h = decodeURIComponent(location.hash).match(/^#play=([\w-]+)~([\d._-]+)$/), sent = h && LV.find(e => e.id === h[1]);
  if (sent) { const Q = h[2].split("_").map(s => s.split(".").map(Number)); if (Q.length === sent.n && Q.every(p => p.length === 2 && p.every(Number.isFinite))) { open(sent, Q.map((p, i) => sent.container === "anchored" && i < 3 ? TRI[i] : SHAPES[sent.container].clamp(p))); toast(`A friend scored ${Math.floor(100 * ratio(board))}%. Beat it!`); history.replaceState(null, "", "#play"); } }
  if (!cur) { const start = LV.find(e => e.container === "anchored" && e.n === 6) || LV[0]; const T = screenPts(start); open(start, T.map((p, i) => i < 3 ? p : SHAPES.triangle.clamp([p[0] + [0, 0, 0, 70, -110, 120][i], p[1] + [0, 0, 0, -50, 70, 40][i]]))); }
}

/* Room 2: balance. */
{
  const e = DATA.points.find(x => x.container === "anchored" && x.n === 5), P0 = screenPts(e), T = e.ties;
  const push = (P, t, i) => { const o = t.filter(j => j !== i), [u, v] = o.map(j => P[j]), p = P[i], s = Math.sign(G.s2(p, u, v)) || 1; return [s * (u[1] - v[1]) / 2, s * (v[0] - u[0]) / 2]; };
  let w = T.map(() => 1 / T.length); // weights on the tied triangles, solved at the best arrangement
  { const F = [3, 4], C = T.map(t => F.flatMap(i => t.includes(i) ? push(P0, t, i) : [0, 0])), n = Math.max(...C.flat().map(Math.abs)); for (let k = 0; k < 60000; k++) { const r = C[0].map((_, j) => C.reduce((s, c, a) => s + w[a] * c[j] / n, 0)); w = w.map((x, a) => x * Math.exp(-.5 * C[a].reduce((s, v, j) => s + v / n * r[j], 0))); const S = w.reduce((a, b) => a + b); w = w.map(x => x / S); } }
  const COL = [PINK, BLUE, "#e07400", "#0b8a75"], K = .62, arrow = (a, b, c) => { const dx = b[0] - a[0], dy = b[1] - a[1], L = Math.hypot(dx, dy) || 1, ux = dx / L, uy = dy / L, h = Math.min(26, L * .6), m = [b[0] - ux * h, b[1] - uy * h]; return `<path d="M${a[0].toFixed(1)} ${a[1].toFixed(1)}L${m[0].toFixed(1)} ${m[1].toFixed(1)}" stroke="${c}" stroke-width="11" stroke-linecap="round"/><path d="M${b[0].toFixed(1)} ${b[1].toFixed(1)}L${(m[0] - uy * h * .62).toFixed(1)} ${(m[1] + ux * h * .62).toFixed(1)}L${(m[0] + uy * h * .62).toFixed(1)} ${(m[1] - ux * h * .62).toFixed(1)}Z" fill="${c}"/>`; };
  const b = new Board($("#whyboard"), { label: "Drag a dot to break the balance", near: 9, color: t => { const k = T.findIndex(x => x.join() === t.join()); return k < 0 ? "none" : COL[k]; }, change(B) {
    let worst = 0; const loops = [3, 4].map((i, q) => { const F = T.map((t, k) => t.includes(i) ? [push(B.P, t, i).map(v => v * w[k] * K * 4), COL[k]] : null).filter(Boolean); let at = [0, 0]; const seg = F.map(([f, c]) => { const a = at; at = [a[0] + f[0], a[1] + f[1]]; return [a, at, c]; }), gap = Math.hypot(...at), X = seg.flatMap(s => [s[0], s[1]]), cx = (Math.min(...X.map(p => p[0])) + Math.max(...X.map(p => p[0]))) / 2, cy = (Math.min(...X.map(p => p[1])) + Math.max(...X.map(p => p[1]))) / 2; worst = Math.max(worst, gap); return { F, gap, svg: `<div><svg viewBox="${(cx - 230).toFixed(0)} ${(cy - 150).toFixed(0)} 460 300" role="img" aria-label="Pushes on dot ${q + 1}, joined end to end">${seg.map(s => arrow(...s)).join("")}${gap > 6 ? `<path d="M${at[0].toFixed(1)} ${at[1].toFixed(1)}L0 0" stroke="${INK}" stroke-width="5" stroke-dasharray="3 13" stroke-linecap="round"/>` : ""}</svg><p>Dot ${q + 1}: ${gap > 6 ? "the loop is open" : "the loop closes"}</p></div>` }; });
    B.q(".extra").innerHTML = [3, 4].map((i, q) => loops[q].F.map(([f, c]) => arrow(B.P[i], [B.P[i][0] + f[0], B.P[i][1] + f[1]], c)).join("")).join("");
    $("#loops").innerHTML = loops.map(l => l.svg).join(""); $("#gapbar").style.width = Math.min(100, worst / 1.6) + "%"; $("#gapsay").textContent = worst < 6 ? "In balance: every loop closes." : worst < 60 ? "Slightly off. The dot feels a push." : "Way off balance."; if (B.held != null) Snd.hum(Math.max(0, 1 - worst / 200));
  } });
  b.load(P0, "anchored", [0, 1, 2]); $("#whyreset").onclick = () => b.set(P0);
  window.WHY = { w, b };
}

/* Room 3: cut and cross out. A true branch and bound for one free dot. */
{
  const c = $("#cutcanvas"); let cells, dead, round, pick, timer, shown = 0; const V = b => [0, 1].map(k => b[0] * TRI[0][k] + b[1] * TRI[1][k] + b[2] * TRI[2][k]);
  const top = t => [0, 1, 2].map(i => Math.max(t[0][i], t[1][i], t[2][i])), bound = t => Math.min(...top(t)), claim = () => $("#claim").value / 100, last = () => claim() > 1 / 3 ? 14 : 7;
  const go = fit(c, (x, w, h) => {
    x.clearRect(0, 0, w, h); const s = Math.min(w / 1000, h / 900); x.scale(s, s); x.lineJoin = "round";
    const path = t => { x.beginPath(); t.forEach((b, i) => { const p = V(b); i ? x.lineTo(...p) : x.moveTo(...p); }); x.closePath(); };
    for (const d of dead) { path(d.t); x.fillStyle = d.r === round ? "#10163a" : `rgb(${20 + 6 * (d.r % 4)},${28 + 8 * (d.r % 4)},${96 + 22 * (d.r % 4)})`; x.fill(); x.strokeStyle = "#2438d6"; x.lineWidth = Math.max(.6, 5 / 2 ** (d.r / 2)); x.stroke(); }
    for (const t of cells) { path(t); x.fillStyle = YEL; x.fill(); x.strokeStyle = "#10163a"; x.lineWidth = Math.max(.6, 5 / 2 ** (round / 2)); x.stroke(); }
    if (pick) { path(pick); x.strokeStyle = PINK; x.lineWidth = 9; x.stroke(); }
    x.fillStyle = "#fff"; for (const p of TRI) { x.beginPath(); x.arc(...p, 17, 0, 7); x.fill(); }
  });
  const say = () => { const n = cells.length, d = dead.length; $("#claimout").textContent = (100 * claim()).toFixed(1) + "%"; $("#proofsay").textContent = !n ? `Every tile is crossed out after ${round} ${round === 1 ? "cut" : "cuts"}. You just proved that ${(100 * claim()).toFixed(1)}% is impossible.` : !round ? "One big tile. Nothing ruled out yet." : round >= last() ? "These tiles will never all fall: this score really can be done! Move the slider up and try a bigger claim." : `${n} ${n === 1 ? "tile" : "tiles"} still alive, ${d} crossed out.`; $("#cut").disabled = $("#cutrun").disabled = !n || round >= last(); };
  const reset = () => { clearInterval(timer); timer = 0; $("#cutrun").textContent = "Keep going"; cells = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]]; dead = []; round = 0; pick = null; $("#tilewhy").textContent = ""; go(); say(); };
  const mid = (a, b) => a.map((v, i) => (v + b[i]) / 2);
  const cut = () => { if (!cells.length || round >= last()) return; round++; pick = null; $("#tilewhy").textContent = ""; const N = []; let k = 0; for (const [a, b, d] of cells) { const ab = mid(a, b), bd = mid(b, d), ad = mid(a, d); for (const t of [[a, ab, ad], [ab, b, bd], [ad, bd, d], [bd, ad, ab]]) if (bound(t) < claim()) { dead.push({ t, r: round }); k++; } else N.push(t); } cells = N; go(); say(); Snd.note(k ? 220 + 40 * round : 180, .16); if (!N.length) { Snd.chord(); confetti(); } };
  $("#cut").onclick = cut; $("#cutreset").onclick = reset; $("#claim").oninput = reset;
  $("#cutrun").onclick = () => { if (timer) { clearInterval(timer); timer = 0; $("#cutrun").textContent = "Keep going"; return; } $("#cutrun").textContent = "Pause"; cut(); timer = setInterval(() => { cut(); if (!cells.length || round >= last()) { clearInterval(timer); timer = 0; $("#cutrun").textContent = "Keep going"; } }, 750); };
  c.onclick = e => { const r = c.getBoundingClientRect(), s = Math.min(r.width / 1000, r.height / 900), p = [(e.clientX - r.left) / s, (e.clientY - r.top) / s], A = G.s2(...TRI), b = [G.s2(p, TRI[1], TRI[2]) / A, G.s2(TRI[0], p, TRI[2]) / A, G.s2(TRI[0], TRI[1], p) / A]; if (Math.min(...b) < 0) return; const inside = t => { const q = t.map(V), S = [G.s2(q[0], q[1], p), G.s2(q[1], q[2], p), G.s2(q[2], q[0], p)]; return S.every(v => v >= 0) || S.every(v => v <= 0); }; const t = cells.find(inside) || dead.find(d => inside(d.t))?.t; if (!t) return; pick = t; const m = 100 * bound(t), ok = m >= 100 * claim() - 1e-9; $("#tilewhy").textContent = ok ? `Alive: the test allows a smallest triangle of up to ${m.toFixed(1)}% here, so this tile must be cut again.` : `Crossed out: wherever the dot sits in this tile, one triangle is at most ${m.toFixed(1)}%. That is below the claim of ${(100 * claim()).toFixed(1)}%.`; go(); };
  reset();
}
