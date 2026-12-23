"use strict";
/* Three rooms, one game: drag something, watch the smallest piece, let it climb. */
const WORLDS = {};
const gauss = () => Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
const ball3 = p => p.map(z => z.toFixed(2)).join();

/* o: kind (in Climb), list, noun, start(e) = winner, random(e), draw(x,w,h,S,state), tips(X) = points that can be dragged,
   put(X,k,p) = X with tip k at p, radius(w,h), first = entry to show, shown = start at the winner */
function world(id, o) {
  const K = Climb[o.kind], L = o.list, el = s => $("#" + id + s), c = el("canvas"); if (!L.length) { $("#" + o.room).hidden = true; return; }
  let cur, X, T, top = 1, pc = 0, tie = [], at = 0, mode = "", run = 0, grab = -1, edges = null;
  const won = () => pc >= 99.9 && grab < 0;
  const view = new Stage3(c, (x, w, h, S) => { if (X) o.draw(x, w, h, S, { X, tie, at: won() ? at % tie.length : 0, won: won(), edges, grab, cur }); });
  function tell() {
    const p = K.shares(X, T), m = Math.min(...p); pc = Math.min(100, 100 * m / top); const w = won();
    tie = p.map((v, t) => [v, T[t]]).filter(([v]) => v <= m * (w ? 1.004 : 1.03)).sort((a, b) => w ? 0 : a[0] - b[0]).map(z => z[1]);
    if (!w) at = 0; edges = o.edges ? o.edges(X, w) : null; view.idle = w || mode ? .004 : TOUCH ? 0 : .0012;
    el("pct").textContent = pc >= 99.9 ? "100" : pc >= 99 ? pc.toFixed(1) : Math.floor(pc); el("meter").firstElementChild.style.transform = `scaleX(${pc / 100})`;
    el("say").textContent = w ? o.name(cur) : mode ? "Climbing…" : pc < 2 ? "Completely flat: a smallest one of zero." : pc > 90 ? "So close. Let them finish the climb." : o.hint;
    el("text").textContent = w ? o.more(cur) + (tie.length > 1 ? ` ${tie.length} ${o.noun} tie for smallest.` : "") : "";
    el("next").hidden = !w; el("next").textContent = `Next smallest ${o.one} (${at % tie.length + 1} of ${tie.length})`; el("best").hidden = w;
  }
  const show = m => { mode = m; el("go").textContent = m === "climb" ? "Stop" : "Let it climb"; if (el("many")) el("many").textContent = m === "many" ? "Stop" : "Try 30 starts"; };
  const halt = () => { run = 0; show(""); };
  function open(e, winner) { halt(); cur = e; at = 0; T = K.subsets(e.n); top = Math.min(...K.shares(o.start(e), T)); $$("#" + id + "chips .chip").forEach((b, i) => b.setAttribute("aria-pressed", L[i] === e)); el("math").innerHTML = `<p>${esc(e.exact)}</p><p class="src">Source: ${esc(e.title)}, ${doi(e.doi)}</p>`; X = winner ? o.start(e) : scatter(); tell(); view.go(); }
  function scatter() { let Y; for (let t = 0; t < 200; t++) { Y = o.random(cur); const r = Math.min(...K.shares(Y, T)) / top; if (r > .03 && r < .45) break; } return Y; }
  const mix = (Y, f, cut) => { if (o.calm) return K.step(Y, T, ...Climb.plan(f)); if (f < cut) { const a = .09 * (1 - f / cut) ** 2; return K.step(K.white(Y.map(v => v.map(z => z + a * gauss()))), T, 8, .03); } return K.step(Y, T, ...Climb.plan((f - cut) / (1 - cut))); };
  const M = o.steps || 3000, end = () => { halt(); if (pc >= 99.5) { Snd.chord(); toast(`There it is: ${o.name(cur).replace(/\.$/, "").toLowerCase()}.`); } tell(); view.go(); };
  function climb() {
    if (mode === "climb") { halt(); tell(); return; } if (won()) X = scatter(); const me = run = Date.now(); show("climb"); let j = 0; X = K.white(X);
    run01(3200, () => run === me, t => { while (j < t * M) X = mix(X, j++ / M, .45); tell(); Snd.hum(pc / 100); if (CALM) view.go(); }, () => { end(); if (pc < 99.5) el("say").textContent = `Stuck at ${Math.floor(pc)}%. A hilltop, but not the highest one. Try again.`; });
  }
  function many() {
    if (mode === "many") { halt(); tell(); return; } const me = run = Date.now(), N = 30; show("many"); let k = 0, j = 0, Y = null, bs = -1, B = null;
    (function chunk() {
      if (run !== me) return; const t0 = performance.now();
      while (k < N && performance.now() - t0 < 40) { if (!Y) { Y = K.white(o.random(cur)); j = 0; } for (let q = 0; q < 100 && j < M; q++) Y = mix(Y, j++ / M, .5); if (j >= M) { const s = Math.min(...K.shares(Y, T)) / top; if (s > bs) { bs = s; B = Y; X = Y; } Y = null; k++; if (bs > .9995) k = N; } }
      if (B) tell(); el("say").textContent = `Start ${Math.min(k + 1, N)} of ${N}. Best so far: ${Math.max(0, Math.floor(100 * bs))}%`; view.go(); if (k < N) return void setTimeout(chunk, 0);
      end(); if (pc < 99.5) toast(`The best of ${N} starts reached ${Math.floor(pc)}%. The proven winner is still higher. Finding it is hard; proving it is harder.`);
    })();
  }
  /* dragging: the canvas asks whether a tip is under the finger */
  const box = () => { const w = c.clientWidth, h = c.clientHeight; return [w / 2, h / 2, o.radius(w, h, X)]; };
  let scale = null, turn = false;
  const bar = document.createElement("div"); bar.className = "mode"; bar.setAttribute("role", "group"); bar.setAttribute("aria-label", "What your finger does"); bar.innerHTML = `<button type="button" aria-pressed="true">Move a ${o.things.slice(0, -1)}</button><button type="button" aria-pressed="false">Turn it around</button>`; c.after(bar);
  [...bar.children].forEach((b, i) => b.onclick = () => { turn = !!i; [...bar.children].forEach((z, k) => z.setAttribute("aria-pressed", k === i)); });
  view.pick = (px, py, finger) => {
    if (finger && turn) return false; const [cx, cy, r] = box(), Q = o.tips(X).map(p => view.at(p)), S = Q.map(q => o.front && q[2] < -.05 ? null : [cx + r * q[0], cy - r * q[1]]);
    const k = nearest(S, px, py, finger ? 110 : 30); if (k < 0) return false; halt(); grab = k; scale = [cx, cy, r, Q[k][2], S[k][0] - px, S[k][1] - py]; return true;
  };
  view.drag = (px, py) => { const [cx, cy, r, z, ox, oy] = scale, q = o.lift([(px + ox - cx) / r, (cy - py - oy) / r], z, o.tips(X)[grab]), R = view.R; X = o.put(X, grab, [0, 1, 2].map(k => R[0][k] * q[0] + R[1][k] * q[1] + R[2][k] * q[2]), cur); tell(); Snd.hum(pc / 100); };
  view.drop = () => { grab = -1; tell(); if (pc >= 97) Snd.chord(); };
  el("chips").innerHTML = L.map(e => `<button class="chip" type="button" aria-label="${e.n} ${o.things}">${e.n}</button>`).join(""); $$("#" + id + "chips .chip").forEach((b, i) => b.onclick = () => open(L[i], false));
  el("go").onclick = climb; if (el("many")) el("many").onclick = many;
  el("scatter").onclick = () => { halt(); X = scatter(); tell(); view.go(); };
  el("best").onclick = () => { halt(); X = o.start(cur); tell(); view.go(); Snd.chord(); };
  el("next").onclick = () => { at++; tell(); view.go(); Snd.note(280 + 14 * (at % tie.length), .16); };
  open(L.find(e => e.n === o.first) || L[0], o.shown);
  WORLDS[id] = { get pct() { return pc; }, get ties() { return tie.length; }, get mode() { return mode; }, open: (n, w) => open(L.find(e => e.n === n), w), climb, many, tips: () => { const [cx, cy, r] = box(); return o.tips(X).map(p => view.at(p)).map(q => [cx + r * q[0], cy - r * q[1], q[2]]); } };
}

/* ---- dots in space ---- */
const biggest = X => Math.max(...X.map(p => Math.hypot(...p)));
world("solid", {
  kind: "solids", room: "solid", list: DATA.solids, first: 6, noun: "pyramids", one: "pyramid", things: "dots", hint: "Drag a blue dot. The yellow pyramid is the smallest.",
  start: e => Climb.solids.white(e.points), random: e => Climb.solids.white(Array.from({ length: e.n }, () => [gauss(), gauss(), gauss()])),
  name: e => `The proven winner for ${e.n} dots in space`, more: () => "Nothing beats it, in any solid shape.", edges: (X, w) => hullEdges(X, w ? 3e-3 : 1e-9),
  radius: (w, h) => Math.min(w, h) * .42, tips: X => X, lift: (p, z) => { const m = Math.hypot(...p); return m > 1.1 ? [p[0] * 1.1 / m, p[1] * 1.1 / m, z] : [...p, z]; }, put: (X, k, p) => X.map((v, i) => i === k ? p : v),
  draw(x, w, h, S, { X, tie, at, edges }) {
    x.clearRect(0, 0, w, h); const r = Math.min(w, h) * .42, Q = X.map(p => S.at(p)), P = q => [w / 2 + r * q[0], h / 2 - r * q[1]], t = tie[at]; x.lineCap = x.lineJoin = "round";
    for (const [a, b] of edges) { const z = Q[a][2] + Q[b][2]; x.beginPath(); x.moveTo(...P(Q[a])); x.lineTo(...P(Q[b])); x.strokeStyle = INK; x.globalAlpha = z > 0 ? 1 : .32; x.lineWidth = z > 0 ? 4.5 : 3; x.stroke(); } x.globalAlpha = 1;
    [0, 1, 2, 3].map(k => t.filter((_, j) => j !== k)).map(f => ({ f, z: f.reduce((s, i) => s + Q[i][2], 0) })).sort((a, b) => a.z - b.z).forEach(({ f }) => { const N = cross3(sub3(Q[f[1]], Q[f[0]]), sub3(Q[f[2]], Q[f[0]])), l = Math.abs(N[2]) / (Math.hypot(...N) || 1); x.beginPath(); f.forEach((i, k) => k ? x.lineTo(...P(Q[i])) : x.moveTo(...P(Q[i]))); x.closePath(); x.fillStyle = `rgb(255,${Math.round(178 + 40 * l)},0)`; x.globalAlpha = .82; x.fill(); x.globalAlpha = 1; x.strokeStyle = INK; x.lineWidth = 2.5; x.stroke(); });
    Q.map((q, i) => ({ q, i })).sort((a, b) => a.q[2] - b.q[2]).forEach(({ q }) => { x.beginPath(); x.arc(...P(q), 11 + 3 * q[2], 0, 7); x.fillStyle = BLUE; x.fill(); x.lineWidth = 4; x.strokeStyle = "#fff"; x.stroke(); });
  }
});

/* ---- spots on a globe ---- */
world("globe", {
  kind: "globe", room: "globe", list: DATA.sphere, first: 12, shown: true, calm: true, steps: 7000, noun: "pairs", one: "pair", things: "spots", front: true, hint: "Drag the yellow spots apart. The pink line joins the closest pair.",
  start: e => e.points.map((u, i) => Climb.globe.spinor(u, e.weights[i])), random: e => e.weights.map(v => { const u = [gauss(), gauss(), gauss()], l = Math.hypot(...u); return Climb.globe.spinor(u.map(z => z / l), v); }),
  name: e => e.plain.split(". ")[0].replace(/[.!]$/, ""), more: e => (e.plain.split(". ").slice(1).join(". ") + ` Its name: ${e.shape.toLowerCase()}.`).trim(),
  radius: (w, h) => Math.min(w, h) * .44, tips: X => X.map(Climb.globe.spot), lift(p) { const m = Math.hypot(...p); return m > .995 ? [p[0] * .995 / m, p[1] * .995 / m, .1] : [...p, Math.sqrt(1 - m * m)]; }, put: (X, k, p) => X.map((f, i) => { if (i !== k) return f; const l = Math.hypot(...p); return Climb.globe.spinor(p.map(z => z / l), Climb.globe.weight(f)); }),
  draw(x, w, h, S, { X, tie, at, won }) {
    x.clearRect(0, 0, w, h); const r = Math.min(w, h) * .44, cx = w / 2, cy = h / 2, P = q => [cx + r * q[0], cy - r * q[1]], n = X.length, tot = X.reduce((s, f) => s + Climb.globe.weight(f), 0);
    x.beginPath(); x.arc(cx, cy, r, 0, 7); x.fillStyle = "#2438d6"; x.fill();
    x.lineCap = "round"; x.lineWidth = 1.4; const ring = f => { for (const front of [0, 1]) { x.beginPath(); let pen = false; for (let k = 0; k <= 72; k++) { const q = S.at(f(k * Math.PI / 36)); if (q[2] >= 0 === !!front) { pen ? x.lineTo(...P(q)) : x.moveTo(...P(q)); pen = true; } else pen = false; } x.strokeStyle = front ? "#7484ff" : "#3346dd"; x.stroke(); } };
    for (let a = 0; a < 6; a++) { const t = a * Math.PI / 6; ring(s => [Math.sin(s) * Math.cos(t), Math.cos(s), Math.sin(s) * Math.sin(t)]); } for (const b of [-.5, 0, .5]) ring(s => [Math.cos(s) * Math.sqrt(1 - b * b), b, Math.sin(s) * Math.sqrt(1 - b * b)]);
    const spot = (q, a, col, al) => { // a round cap of angular size a
      const e = Math.abs(q[2]) < .9 ? [0, 0, 1] : [1, 0, 0]; let u = cross3(q, e); const l = Math.hypot(...u); u = u.map(v => v / l); const v = cross3(q, u); x.beginPath(); for (let k = 0; k < 40; k++) { const t = k * Math.PI / 20, p = [0, 1, 2].map(i => Math.cos(a) * q[i] + Math.sin(a) * (Math.cos(t) * u[i] + Math.sin(t) * v[i])); if (p[2] < 0 && q[2] > 0) { const m = Math.hypot(p[0], p[1]); p[0] /= m; p[1] /= m; } k ? x.lineTo(...P(p)) : x.moveTo(...P(p)); } x.closePath(); x.globalAlpha = al; x.fillStyle = col; x.fill(); x.globalAlpha = 1; };
    const Q = X.map(f => S.at(Climb.globe.spot(f))), size = i => .26 * Math.sqrt(Climb.globe.weight(X[i]) * n / tot) * Math.sqrt(6 / n);
    Q.forEach((q, i) => { if (q[2] <= 0) spot(q, size(i), "#8fa0ff", .4); });
    for (const front of [0, 1]) tie.forEach(([i, j], t) => { const a = Q[i], b = Q[j], o = Math.acos(Math.max(-1, Math.min(1, dot3(a, b)))); if (o > 3.13 || o < 1e-6) return; let pen = false; x.beginPath(); for (let k = 0; k <= 24; k++) { const s = k / 24, m = [0, 1, 2].map(c => (Math.sin((1 - s) * o) * a[c] + Math.sin(s * o) * b[c]) / Math.sin(o)); if (m[2] >= 0 === !!front) { pen ? x.lineTo(...P(m)) : x.moveTo(...P(m)); pen = true; } else pen = false; } x.strokeStyle = won && t === at ? "#fff" : PINK; x.lineWidth = front ? 6 : 3; x.globalAlpha = front ? 1 : .4; x.stroke(); x.globalAlpha = 1; });
    Q.forEach((q, i) => { if (q[2] > 0) spot(q, size(i), YEL, 1); });
  }
});

/* ---- lines through space ---- */
world("axes", {
  kind: "lines", room: "axes", list: DATA.real3, first: 6, noun: "boxes", one: "box", things: "lines", hint: "Drag the blue end of a line. The pink box is the smallest.",
  start: e => Climb.lines.white(e.columns), random: e => Climb.lines.white(Array.from({ length: e.n }, () => { const u = [gauss(), gauss(), gauss()], l = Math.hypot(...u); return u.map(z => z / l); })),
  name: e => e.shape[0].toUpperCase() + e.shape.slice(1), more: e => ({ 6: "Join the ends and a twenty-sided die appears.", 10: "Join the ends and a twelve-sided die appears.", 7: "Lopsided, and still nothing beats it.", 8: "Lopsided, and still nothing beats it.", 11: "No symmetry at all, and still nothing beats it." }[e.n] || "Nothing beats it."), edges: (X, w) => w ? hullEdges([...X, ...X.map(c => c.map(v => -v))], 4e-3) : [],
  radius: (w, h, X) => Math.min(w, h) * .45 / biggest(X), tips: X => [...X, ...X.map(c => c.map(v => -v))],
  lift(p, z, tip) { const l = Math.hypot(...tip), m = Math.hypot(...p), s = z < 0 ? -1 : 1; return m > .98 * l ? [p[0] * .98 * l / m, p[1] * .98 * l / m, s * .199 * l] : [...p, s * Math.sqrt(l * l - m * m)]; }, put: (X, k, p) => X.map((v, i) => i === k ? p : i + X.length === k ? p.map(z => -z) : v),
  draw(x, w, h, S, { X, tie, at, edges }) {
    x.clearRect(0, 0, w, h); const r = Math.min(w, h) * .45 / biggest(X), C = X.map(c => S.at(c)), D = [...C, ...C.map(c => c.map(v => -v))], P = q => [w / 2 + r * q[0], h / 2 - r * q[1]], t = tie[at]; x.lineCap = x.lineJoin = "round";
    const ln = (a, b, c, l) => { x.beginPath(); x.moveTo(...P(a)); x.lineTo(...P(b)); x.strokeStyle = c; x.lineWidth = l; x.stroke(); };
    for (const [a, b] of edges) ln(D[a], D[b], D[a][2] + D[b][2] > 0 ? "#7f8dea" : "#d5daf9", 3.5);
    C.forEach((c, i) => { if (!t.includes(i)) ln(c.map(v => -v), c, BLUE, 6); });
    const [a, b, c] = t.map(i => C[i].map(v => v * .78)), O = [0, 0, 0], add = (...V) => [0, 1, 2].map(k => V.reduce((q, v) => q + v[k], 0) - (a[k] + b[k] + c[k]) / 2), depth = f => f.reduce((k, v) => k + v[2], 0);
    for (const f of [[O, a, b], [O, b, c], [O, a, c], [c, a, b], [a, b, c], [b, a, c]].map(([o, u, v]) => [add(o), add(o, u), add(o, u, v), add(o, v)]).sort((p, q) => depth(p) - depth(q))) { x.beginPath(); f.forEach((p, k) => k ? x.lineTo(...P(p)) : x.moveTo(...P(p))); x.closePath(); x.fillStyle = PINK; x.globalAlpha = .5; x.fill(); x.globalAlpha = 1; x.strokeStyle = INK; x.lineWidth = 1.6; x.stroke(); }
    t.forEach(i => ln(C[i].map(v => -v), C[i], INK, 8));
    D.map(q => q).sort((p, q) => p[2] - q[2]).forEach(q => { x.beginPath(); x.arc(...P(q), 8 + 2 * q[2] / biggest(X), 0, 7); x.fillStyle = BLUE; x.fill(); x.lineWidth = 3; x.strokeStyle = "#fff"; x.stroke(); });
  }
});
