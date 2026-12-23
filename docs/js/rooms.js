"use strict";
/* Arrows (real 2 x n frames) and the tilings they generate. */
const F2 = {
  even: n => Array.from({ length: n }, (_, k) => { const a = Math.PI * k / n + (k % 2 ? Math.PI : 0) + Math.PI / 2; return [Math.cos(a), Math.sin(a)]; }),
  white(F) { // same row space, orthonormal rows
    let a = 0, b = 0, d = 0; for (const [x, y] of F) { a += x * x; b += x * y; d += y * y; } const q = Math.sqrt(a * d - b * b), t = Math.sqrt(a + d + 2 * q), A = (a + q) / t, B = b / t, D = (d + q) / t, e = A * D - B * B;
    return F.map(([x, y]) => [(D * x - B * y) / e, (A * y - B * x) / e]);
  },
  shares(F) { const W = F2.white(F), S = []; for (let i = 0; i < F.length; i++) for (let j = i + 1; j < F.length; j++) S.push({ i, j, p: (W[i][0] * W[j][1] - W[i][1] * W[j][0]) ** 2 }); return S; },
  best: n => 4 / n ** 2 * Math.sin(Math.PI / n) ** 2
};

{ /* ---- the fan and the storm ---- */
  let n = 5, F = [], pair = null, storm = null; const R = 225, C = 280, host = $("#fan");
  host.innerHTML = `<svg viewBox="0 0 560 560" role="group" aria-label="Sensor arrows you can turn"><circle cx="280" cy="280" r="225" fill="none" stroke="#c3caf3" stroke-width="3" stroke-dasharray="2 12" stroke-linecap="round"/><g class="patch"></g><g class="arr"></g><g class="bolts"></g><g class="tips"></g></svg>`;
  const svg = host.firstElementChild, q = s => svg.querySelector(s), P = v => [C + R * v[0], C - R * v[1]];
  // a heart, as a list of points
  const heart = Array.from({ length: 150 }, (_, k) => { const t = 2 * Math.PI * k / 150; return [16 * Math.sin(t) ** 3 / 17, (13 * Math.cos(t) - 5 * Math.cos(2 * t) - 2 * Math.cos(3 * t) - Math.cos(4 * t) + 2.5) / 17]; });
  let seed = 7; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647, gauss = () => Math.sqrt(-2 * Math.log(rnd())) * Math.cos(2 * Math.PI * rnd());
  const noise = heart.map(() => Array.from({ length: 9 }, () => .012 * gauss()));
  const left = () => storm === "worst" ? [pair.i, pair.j] : storm; // the two sensors that survive
  const paintHeart = fit($("#heart"), (x, w, h) => {
    x.clearRect(0, 0, w, h); if (!pair) return; const W = F2.white(F), at = left(), s = w * .34, X = p => w / 2 + s * p[0], Y = p => h / 2 - s * p[1], lim = v => Math.max(-3, Math.min(3, v));
    const seen = heart.map((p, k) => { // the heart as the sensors still working would report it
      if (!at) return [0, 1].map(c => p[c] + W.reduce((q, f, l) => q + noise[k][l] * f[c], 0));
      const [i, j] = at, a = W[i], b = W[j], d = a[0] * b[1] - a[1] * b[0], e = noise[k][i], f = noise[k][j]; return Math.abs(d) < 1e-9 ? [9, 9] : [p[0] + (e * b[1] - f * a[1]) / d, p[1] + (f * a[0] - e * b[0]) / d].map(lim);
    });
    x.beginPath(); heart.forEach((p, k) => k ? x.lineTo(X(p), Y(p)) : x.moveTo(X(p), Y(p))); x.closePath(); x.lineWidth = 3; x.strokeStyle = "#9aa6ee"; x.setLineDash([2, 9]); x.lineCap = "round"; x.stroke(); x.setLineDash([]);
    x.beginPath(); seen.forEach((q, k) => k ? x.lineTo(X(q), Y(q)) : x.moveTo(X(q), Y(q))); x.closePath(); x.fillStyle = PINK; x.globalAlpha = .25; x.fill(); x.globalAlpha = 1; x.lineJoin = "round"; x.lineWidth = 3.5; x.strokeStyle = PINK; x.stroke();
  });
  function draw() {
    const S = F2.shares(F); pair = S.reduce((a, b) => b.p < a.p - 1e-12 ? b : a); const r = Math.min(1, pair.p / F2.best(n)), live = left(), at = live || [pair.i, pair.j], a = F[at[0]], b = F[at[1]], sh = S.find(s => s.i === at[0] && s.j === at[1]).p, bad = sh <= pair.p * 1.001, col = bad ? PINK : "#0b8a75";
    // an arrow and its opposite measure the same thing, so show the narrow gap between the two lines
    const back = a[0] * b[0] + a[1] * b[1] < 0, tail = v => { const [x, y] = P(v.map(z => -z)); return `<path d="M280 280L${x.toFixed(1)} ${y.toFixed(1)}" stroke="${col}" stroke-width="5" stroke-dasharray="3 12" stroke-linecap="round"/>`; }, wedge = B => `<path d="M${[[0, 0], ...B].map(v => P(v).map(z => z.toFixed(1)).join()).join("L")}Z" fill="${col}" fill-opacity=".38"/>`, neg = v => v.map(z => -z);
    q(".patch").innerHTML = back ? wedge([a, neg(b)]) + tail(b) : wedge([a, b]);
    q(".arr").innerHTML = F.map((v, k) => { const [x, y] = P(v), L = Math.hypot(...v), ux = v[0] / L, uy = -v[1] / L, on = at.includes(k), lost = live && !on, c = on ? col : lost ? "#a9b0cf" : BLUE; return `<g opacity="${lost ? .55 : 1}"><path d="M280 280L${(x - ux * 20).toFixed(1)} ${(y - uy * 20).toFixed(1)}" stroke="${c}" stroke-width="9" stroke-linecap="round"/><path d="M${x.toFixed(1)} ${y.toFixed(1)}l${(-ux * 30 - uy * 15).toFixed(1)} ${(-uy * 30 + ux * 15).toFixed(1)}l${(uy * 30).toFixed(1)} ${(-ux * 30).toFixed(1)}Z" fill="${c}"/></g>${lost ? `<path d="M${(x - 15).toFixed(1)} ${(y - 15).toFixed(1)}l30 30m0-30l-30 30" stroke="${INK}" stroke-width="7" stroke-linecap="round"/>` : ""}`; }).join("");
    $("#fancap").textContent = (live ? "Only the two colored sensors survived. " : "Drag an arrow tip to turn it. Pink marks the weakest pair. ") + (back ? "An arrow and its opposite measure the same thing, so what counts is the gap to the dotted line." : "The narrower the gap, the less the two tell you apart.");
    for (const [k, on] of [["none", !storm], ["worst", storm === "worst"], ["rand", Array.isArray(storm)]]) $("#storm" + k).setAttribute("aria-pressed", on);
    [...q(".tips").children].forEach((t, k) => { const [x, y] = P(F[k]); t.setAttribute("cx", x); t.setAttribute("cy", y); });
    const pc = 100 * r; $("#fanpct").textContent = pc >= 99.95 ? "100" : Math.floor(pc); $("#fanmeter span").style.transform = `scaleX(${r})`; $("#fannout").textContent = n;
    const z = !live ? `All ${n} sensors are working, so the heart is clear. Now send a storm.` : sh < 1e-7 ? "The two arrows line up, so the picture is lost." : (!bad ? "A luckier storm. " : r > .97 ? `The best anyone can do with ${n} sensors. ` : "") + (sh > .04 ? "The heart comes through clearly." : sh > .012 ? "The heart is shaky, but you can still see it." : "These two sensors nearly agree with each other, so the picture falls apart."); $("#heartcap").textContent = z;
    paintHeart(); return r;
  }
  function tips() { q(".tips").innerHTML = F.map((_, k) => `<circle r="34" fill="transparent" class="dot" tabindex="0" role="button" aria-label="Arrow ${k + 1}. Left and right arrow keys turn it."/>`).join(""); [...q(".tips").children].forEach((t, k) => {
    const set = (a, l) => { F[k] = [l * Math.cos(a), l * Math.sin(a)]; Snd.hum(draw()); };
    t.addEventListener("keydown", e => { const s = { ArrowLeft: 1, ArrowRight: -1 }[e.key]; if (!s) return; e.preventDefault(); set(Math.atan2(F[k][1], F[k][0]) + s * .035, Math.hypot(...F[k])); });
  }); }
  let hold = -1, shift = [0, 0]; const px = () => svg.getBoundingClientRect().width / 560, tipAt = (x, y, f) => nearest(F.map(v => P(v).map(z => z * px())), x, y, f ? 80 : 30);
  handle(svg, {
    hit: (x, y, f) => tipAt(x, y, f) >= 0,
    start: (x, y, f) => { anim++; hold = tipAt(x, y, f); const p = P(F[hold]).map(z => z * px()); shift = [p[0] - x, p[1] - y]; draw(); },
    move: (x, y) => { const m = px(), a = ((x + shift[0]) / m - C) / R, b = (C - (y + shift[1]) / m) / R, t = Math.atan2(b, a), l = Math.max(.35, Math.min(1.1, Math.hypot(a, b))); F[hold] = [l * Math.cos(t), l * Math.sin(t)]; Snd.hum(draw()); },
    end: () => { hold = -1; }
  });
  let anim = 0; function glide(T) { const A = F.map(v => [Math.atan2(v[1], v[0]), Math.hypot(...v)]), id = ++anim, E = T.map((v, i) => { let a = Math.atan2(v[1], v[0]) - A[i][0]; a -= 2 * Math.PI * Math.round(a / 2 / Math.PI); return [a, Math.hypot(...v) - A[i][1]]; }); run01(650, () => id === anim, t => { const s = t * t * (3 - 2 * t); F = A.map(([a, l], i) => { const b = a + s * E[i][0], m = l + s * E[i][1]; return [m * Math.cos(b), m * Math.sin(b)]; }); draw(); }); }
  const mess = () => F2.even(n).map(v => { const a = Math.atan2(v[1], v[0]) + (Math.random() - .5) * 1.3, l = .7 + .35 * Math.random(); return [l * Math.cos(a), l * Math.sin(a)]; });
  $("#fann").oninput = e => { anim++; n = +e.target.value; F = F2.even(n); if (Array.isArray(storm)) storm = null; tips(); draw(); };
  $("#fanbest").onclick = () => { // turn the arrows to evenly spaced lines, keeping their order
    const ang = v => ((Math.atan2(v[1], v[0]) % Math.PI) + Math.PI) % Math.PI, I = F.map((_, i) => i).sort((a, b) => ang(F[a]) - ang(F[b])), E = F2.even(n).sort((a, b) => ang(a) - ang(b)), T = []; I.forEach((i, k) => { T[i] = E[k]; }); glide(T); };
  $("#fanmess").onclick = () => glide(mess());
  function strike() { // lightning on every sensor that is lost
    draw(); Snd.note(110, .5); if (CALM) return; const at = left();
    q(".bolts").innerHTML = F.map((v, k) => { if (at.includes(k)) return ""; const [x, y] = P(v), d = x < 280 ? 1 : -1; return `<path d="M${(x + 46 * d).toFixed(1)} -20L${(x - 12 * d).toFixed(1)} ${(y * .5).toFixed(1)}l${26 * d} 6L${x.toFixed(1)} ${y.toFixed(1)}" fill="none" stroke="#ffd400" stroke-width="11" stroke-linejoin="round" stroke-linecap="round"/>`; }).join("");
  }
  $("#stormnone").onclick = () => { storm = null; q(".bolts").innerHTML = ""; draw(); };
  $("#stormworst").onclick = () => { storm = "worst"; strike(); };
  $("#stormrand").onclick = () => { const O = F2.shares(F).filter(s => !Array.isArray(storm) || s.i !== storm[0] || s.j !== storm[1]), s = O[Math.floor(Math.random() * O.length)]; storm = [s.i, s.j]; strike(); };
  F = F2.even(5); F[1] = [Math.cos(4.21), Math.sin(4.21)]; F[3] = [.8 * Math.cos(-1.1), .8 * Math.sin(-1.1)]; tips(); draw();
}

{ /* ---- the endless floor: de Bruijn's grid method ---- */
  const c = $("#tiles"), off = [3.1, 1.7], g0 = [.137, .421, .683, .259, .871, .533, .313, .749, .097]; let n = 5, bend = 0, W, S, low, tied;
  const COL = ["#ffd400", "#ffffff", "#8fa0ff", "#5468f0", "#8fe3d4", "#ffb56b", "#c9d0ff", "#3a4de6"];
  function frame() { const F = Array.from({ length: n }, (_, k) => { const a = Math.PI * k / n + .13 + (k === 1 ? bend * Math.PI / n * .92 : 0); return [Math.cos(a), Math.sin(a)]; }); W = F2.white(F); S = F2.shares(F); low = S.reduce((a, b) => b.p < a.p - 1e-10 ? b : a); tied = new Set(S.filter(s => s.p < low.p * 1.001).map(s => s.i * 9 + s.j)); $("#rare").textContent = (100 * low.p).toFixed(low.p < .001 ? 2 : 1) + "%"; $("#rarebest").textContent = (100 * F2.best(n)).toFixed(1) + "%"; $("#tnout").textContent = n; }
  const go = fit(c, (x, w, h) => {
    if (!W) return; x.fillStyle = BLUE; x.fillRect(0, 0, w, h); const edge = w < 600 ? 34 : 46, U = edge / Math.sqrt(2 / n), pad = 3.2, x0 = off[0] - w / 2 / U - pad, x1 = off[0] + w / 2 / U + pad, y0 = off[1] - h / 2 / U - pad, y1 = off[1] + h / 2 / U + pad;
    const mean = [0, 1].map(k => W.reduce((s, f, l) => s + (g0[l] + .5) * f[k], 0)); x.lineWidth = 1.6; x.strokeStyle = INK; x.lineJoin = "round";
    const rng = l => { const f = W[l], v = [[x0, y0], [x0, y1], [x1, y0], [x1, y1]].map(p => f[0] * p[0] + f[1] * p[1] + g0[l]); return [Math.ceil(Math.min(...v)), Math.floor(Math.max(...v))]; };
    for (const { i, j } of S) {
      const a = W[i], b = W[j], d = a[0] * b[1] - a[1] * b[0]; if (Math.abs(d) < 1e-6) continue; const [i0, i1] = rng(i), [j0, j1] = rng(j), key = i * 9 + j, gap = Math.min(j - i, n - j + i);
      x.fillStyle = low.i === i && low.j === j ? PINK : tied.has(key) ? "#ffb3c1" : COL[(gap * 2 + (i % 2)) % COL.length]; x.beginPath();
      for (let k = i0; k <= i1; k++) for (let m = j0; m <= j1; m++) {
        const u = k - g0[i], v = m - g0[j], px = (u * b[1] - v * a[1]) / d, py = (v * a[0] - u * b[0]) / d; if (px < x0 || px > x1 || py < y0 || py > y1) continue;
        let X = 0, Y = 0; for (let l = 0; l < n; l++) { const K = l === i ? k : l === j ? m : Math.ceil(W[l][0] * px + W[l][1] * py + g0[l]); X += K * W[l][0]; Y += K * W[l][1]; }
        const sx = w / 2 + U * (X - mean[0] - off[0]), sy = h / 2 - U * (Y - mean[1] - off[1]), ax = U * a[0], ay = -U * a[1], bx = U * b[0], by = -U * b[1];
        x.moveTo(sx, sy); x.lineTo(sx + ax, sy + ay); x.lineTo(sx + ax + bx, sy + ay + by); x.lineTo(sx + bx, sy + by); x.closePath();
      }
      x.fill(); x.stroke();
    }
    window.TILE_U = U;
  });
  frame(); go();
  $("#tn").oninput = e => { n = +e.target.value; frame(); go(); }; $("#tbend").oninput = e => { bend = e.target.value / 100; frame(); go(); };
  let p = null, vel = [0, 0], id = 0; const pan = (dx, dy) => { off[0] -= dx / window.TILE_U; off[1] += dy / window.TILE_U; go(); };
  handle(c, {
    hit: () => true, start: (x, y) => { p = [x, y]; vel = [0, 0]; id++; }, move: (x, y) => { vel = [x - p[0], y - p[1]]; p = [x, y]; pan(...vel); },
    end: () => { p = null; const me = ++id; if (!CALM) (function f() { if (me !== id || Math.hypot(...vel) < .3) return; vel = vel.map(v => v * .95); pan(...vel); requestAnimationFrame(f); })(); }
  });
  c.addEventListener("keydown", e => { const k = { ArrowLeft: [40, 0], ArrowRight: [-40, 0], ArrowUp: [0, 40], ArrowDown: [0, -40] }[e.key]; if (k) { e.preventDefault(); pan(...k); } });
}
