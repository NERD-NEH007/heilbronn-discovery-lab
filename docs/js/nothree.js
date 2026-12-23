"use strict";
/* No three in a row, with all the mirror symmetry of a square: a puzzle on small boards, the proved maxima on big ones. */
{
  const c = $("#n3canvas"), B = DATA.no3; let n = 10, mine = [], best = null, big = null, flash = null, hover = null;
  const img = (i, j, n) => { const m = n - 1, S = new Map(); for (const [a, b] of [[i, j], [m - i, j], [i, m - j], [m - i, m - j], [j, i], [m - j, i], [j, m - i], [m - j, m - i]]) S.set(a * 100 + b, [a, b]); return [...S.values()]; };
  const col = (p, q, r) => (q[0] - p[0]) * (r[1] - p[1]) === (q[1] - p[1]) * (r[0] - p[0]);
  function bad(P) { for (const [i, j, k] of G.triples(P.length)) if (col(P[i], P[j], P[k])) return [P[i], P[j], P[k]]; return null; }
  const pts = () => mine.flat();

  /* the exact maximum on a small board: every combination of mirrored groups is tried or ruled out */
  function solve(n) {
    const O = [], seen = new Set(); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { if (seen.has(i * 100 + j)) continue; const o = img(i, j, n); o.forEach(p => seen.add(p[0] * 100 + p[1])); if (!bad(o)) O.push(o); }
    O.sort((a, b) => b.length - a.length); const m = O.length, two = [], three = {};
    const mix = (...S) => { const P = S.flat(); return !bad(P); };
    for (let a = 0; a < m; a++) { two[a] = []; for (let b = a + 1; b < m; b++) two[a][b] = mix(O[a], O[b]); }
    const ok3 = (a, b, c) => { const k = (a * m + b) * m + c; if (!(k in three)) { let good = true; out: for (const p of O[a]) for (const q of O[b]) for (const r of O[c]) if (col(p, q, r)) { good = false; break out; } three[k] = good; } return three[k]; };
    let top = 0, pick = [], tried = 0; const suf = Array(m + 1).fill(0); for (let i = m - 1; i >= 0; i--) suf[i] = suf[i + 1] + O[i].length;
    (function go(from, S, size, cand) { tried++; if (size > top) { top = size; pick = S.map(i => O[i]); } let left = cand.reduce((s, i) => s + O[i].length, 0); for (let x = 0; x < cand.length; x++) { if (Math.min(size + left, 2 * n) <= top) return; const a = cand[x]; left -= O[a].length; go(a + 1, [...S, a], size + O[a].length, cand.slice(x + 1).filter(b => two[a][b] && S.every(s => ok3(s, a, b)))); } })(0, [], 0, O.map((_, i) => i));
    return { top, pick, tried };
  }

  const go = fit(c, (x, w, h) => {
    x.clearRect(0, 0, w, h); const N = big ? big.n : n, s = Math.min(w, h) / (N + .6), o = .3 * s, at = (i, j) => [o + (i + .5) * s, o + (N - .5 - j) * s];
    for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) { x.fillStyle = (i + j) % 2 ? "#e4e8ff" : "#f7f8ff"; x.fillRect(o + i * s, o + j * s, s + .5, s + .5); }
    if (hover && !big) { x.fillStyle = "#ffe97a"; for (const [i, j] of img(...hover, N)) x.fillRect(o + i * s, o + (N - 1 - j) * s, s, s); }
    const P = big ? big.points : pts(), mid = (N - 1) / 2, R = mid * Math.SQRT2;
    for (const p of P) { const [a, b] = at(...p), d = Math.hypot(p[0] - mid, p[1] - mid) / R; x.beginPath(); x.arc(a, b, s * (big ? .62 : .36), 0, 7); x.fillStyle = big ? [PINK, "#ff9a3d", BLUE, "#0b8a75"][Math.min(3, Math.floor(d * 4))] : BLUE; x.fill(); }
    if (flash) { const [p, q, r] = flash.map(p => at(...p)), far = [[p, q], [p, r], [q, r]].sort((A, B) => Math.hypot(B[0][0] - B[1][0], B[0][1] - B[1][1]) - Math.hypot(A[0][0] - A[1][0], A[0][1] - A[1][1]))[0]; x.beginPath(); x.moveTo(...far[0]); x.lineTo(...far[1]); x.strokeStyle = PINK; x.lineWidth = Math.max(4, s * .16); x.lineCap = "round"; x.stroke(); }
  });
  const say = t => { $("#n3say").textContent = t; };
  const tell = () => { const k = pts().length; say(!k ? "Tap a square. Its mirror images fill in by themselves." : best && k >= best.top ? `${k} stones: the most possible on this board!` : `${k} stones, and no three in a row.`); $("#n3text").textContent = "Any straight line counts, even a steep or slanted one, with gaps between the stones."; };
  function board(k) { big = null; n = k; mine = []; best = null; flash = null; $$("#n3chips .chip").forEach(b => b.setAttribute("aria-pressed", +b.dataset.n === k)); $("#n3big").value = 0; tell(); go(); }
  function put(i, j) {
    if (big) { return; } flash = null; const o = img(i, j, n), k = mine.findIndex(g => g.some(p => p[0] === i && p[1] === j)); if (k >= 0) { mine.splice(k, 1); tell(); go(); return; }
    const b = bad([...pts(), ...o]); if (b) { const keep = mine; mine = [...mine, o]; flash = b; say("Three in a row! That one can't stay."); go(); Snd.note(160, .3); const me = flash; setTimeout(() => { if (flash !== me) return; mine = keep; flash = null; tell(); go(); }, 1100); return; }
    mine.push(o); Snd.note(300 + 12 * pts().length, .14); tell(); go(); if (best && pts().length >= best.top) { confetti(); Snd.chord(); }
  }
  const cell = e => { const r = c.getBoundingClientRect(), s = Math.min(r.width, r.height) / (n + .6), i = Math.floor((e.clientX - r.left) / s - .3), j = n - 1 - Math.floor((e.clientY - r.top) / s - .3); return i >= 0 && j >= 0 && i < n && j < n ? [i, j] : null; };
  c.onclick = e => { const p = cell(e); if (p && !flash) put(...p); }; c.onpointermove = e => { if (big || e.pointerType === "touch") return; hover = cell(e); go(); }; c.onpointerleave = () => { hover = null; go(); };
  c.onkeydown = e => { const k = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[e.key]; if (big) return; if (k) { e.preventDefault(); hover = hover ? [Math.max(0, Math.min(n - 1, hover[0] + k[0])), Math.max(0, Math.min(n - 1, hover[1] + k[1]))] : [0, n - 1]; go(); } else if ((e.key === "Enter" || e.key === " ") && hover && !flash) { e.preventDefault(); put(...hover); } };
  $("#n3solve").onclick = () => { if (big) board(n); best = solve(n); mine = best.pick; flash = null; go(); say(`With all its mirror images, ${best.top} stones is the most.`); $("#n3text").textContent = `Your browser just made sure, by checking ${best.tried.toLocaleString("en-US")} cases and ruling out the rest. Clear the board and see if you can get ${best.top} yourself.`; };
  $("#n3clear").onclick = () => { const b = best; board(n); best = b; };
  $("#n3chips").innerHTML = [8, 10, 12, 14].map(k => `<button class="chip" type="button" data-n="${k}">${k} × ${k}</button>`).join(""); $("#n3chips").onclick = e => { const b = e.target.closest("[data-n]"); if (b) board(+b.dataset.n); };
  const R = $("#n3big"); R.max = B.length; R.oninput = () => { const k = +R.value; if (!k) return board(n); big = B[k - 1]; flash = null; $$("#n3chips .chip").forEach(b => b.setAttribute("aria-pressed", false)); say(`${big.n} × ${big.n}: exactly ${big.maximum} stones is the most.`); $("#n3text").textContent = "Proved by computer for every odd board from 41 to 71, and for 48, among patterns with all the mirror symmetry of a square."; go(); };
  board(10); window.N3 = { solve };
}
