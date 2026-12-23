"use strict";
/* Balls resting on a table: guess first, then look. */
{ /* ---- balls ---- */
  const L = DATA.balls; let cur, B = [];
  const HUE = [[255, 212, 0], [36, 56, 214], [143, 227, 212], [255, 255, 255], [255, 154, 61]];
  const view = new Stage3($("#ballcanvas"), (x, w, h, S) => {
    x.clearRect(0, 0, w, h); if (!cur) return;
    const s = Math.min(w, h) / cur.span, P = q => [w / 2 + s * q[0], h * .54 - s * q[1]], X = (a, b, z) => S.at([a, z, -b]);
    x.beginPath(); cur.floor.forEach(([a, b], k) => { const p = P(X(a, b, 0)); k ? x.lineTo(...p) : x.moveTo(...p); }); x.closePath(); x.fillStyle = "#fff"; x.fill();
    for (const b of B) { x.beginPath(); for (let k = 0; k < 24; k++) { const t = k * Math.PI / 12, p = P(X(b.x + .8 * b.r * Math.cos(t), b.y + .8 * b.r * Math.sin(t), 0)); k ? x.lineTo(...p) : x.moveTo(...p); } x.closePath(); x.fillStyle = "#c9d0ff"; x.fill(); }
    B.map(b => ({ b, q: X(b.x, b.y, b.r) })).sort((a, b) => a.q[2] - b.q[2]).forEach(({ b, q }) => {
      const [cx, cy] = P(q), r = s * b.r, c = HUE[b.k % 5], g = x.createRadialGradient(cx - r * .35, cy - r * .42, r * .08, cx, cy, r);
      g.addColorStop(0, `rgb(${c.map(v => Math.round(v + (255 - v) * .6))})`); g.addColorStop(.45, `rgb(${c})`); g.addColorStop(1, `rgb(${c.map(v => Math.round(v * .6))})`);
      x.beginPath(); x.arc(cx, cy, r, 0, 7); x.fillStyle = g; x.fill();
    });
  });
  view.R = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; view.turn(.5, .62);
  function open(e) {
    cur = e; const key = b => b.diameter.toFixed(6), sizes = [...new Set(e.balls.map(key))].sort().reverse(); B = [];
    if (e.lattice) {
      const [u, v] = e.lattice, m = 2.05;
      for (let i = -6; i <= 6; i++) for (let j = -6; j <= 6; j++) for (const b of e.balls) { const x = b.x + i * u[0] + j * v[0], y = b.y + i * u[1] + j * v[1]; if (Math.max(Math.abs(x), Math.abs(y)) <= m) B.push({ x, y, r: b.diameter / 2, k: sizes.indexOf(key(b)) }); }
      cur.floor = [[-2.6, -2.6], [2.6, -2.6], [2.6, 2.6], [-2.6, 2.6]]; cur.span = 7.4;
    } else {
      const X = e.balls.map(b => b.x), Y = e.balls.map(b => b.y), a = (Math.min(...X) + Math.max(...X)) / 2, c = (Math.min(...Y) + Math.max(...Y)) / 2, W = (Math.max(...X) - Math.min(...X)) / 2 + 1;
      B = e.balls.map((b, i) => ({ x: b.x - a, y: b.y - c, r: b.diameter / 2, k: i })); cur.floor = [[-W, -1.6], [W, -1.6], [W, 1.6], [-W, 1.6]]; cur.span = 2 * W + .5;
    }
    $$("#ballchips .chip").forEach((b, i) => b.setAttribute("aria-pressed", L[i] === e));
    $("#ballsay").textContent = e.score == null ? e.name : `${e.name}: ${e.score >= .99995 ? "100" : (100 * e.score).toFixed(0)}% efficient`;
    $("#balltext").textContent = e.plain; $("#ballfair").hidden = e.score == null; $("#ballmeter span").style.transform = `scaleX(${e.score || 0})`; view.R = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; view.v = [0, 0]; view.idle = e.lattice ? .004 : 0; view.turn(e.lattice ? .5 : 0, e.lattice ? 1.05 : .3); view.go();
  }
  $("#ballchips").innerHTML = L.map(e => `<button class="chip" type="button">${esc(e.short)}</button>`).join("");
  $$("#ballchips .chip").forEach((b, i) => { b.onclick = () => open(L[i]); });
  open(L.find(e => e.short === "Fill the holes") || L[0]);
  const reveal = yes => { $("#ballask").hidden = true; $("#ballrest").hidden = false; $("#ballanswer").textContent = yes ? "It feels like it should. But no." : "Right. Equal balls win."; open(L[0]); Snd.chord(); };
  $("#ballyes").onclick = () => reveal(true); $("#ballno").onclick = () => reveal(false);
}
