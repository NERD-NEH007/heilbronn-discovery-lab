"use strict";
/* Shared tools: geometry, the draggable board, sound, 3D stage, small helpers. */
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const INK = "#10163a", BLUE = "#2438d6", PINK = "#ff3d62", YEL = "#ffd400";
const CALM = matchMedia("(prefers-reduced-motion:reduce)").matches;
const doi = d => `<a href="https://doi.org/${esc(d)}">doi.org/${esc(d)}</a>`;

/* ---------- geometry ---------- */
const G = {
  triples(n) { const T = []; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) T.push([i, j, k]); return T; },
  s2(a, b, c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]); },
  area(a, b, c) { return Math.abs(G.s2(a, b, c)) / 2; },
  hull(P) {
    const I = P.map((_, i) => i).sort((a, b) => P[a][0] - P[b][0] || P[a][1] - P[b][1]), h = [];
    for (const pass of [I, [...I].reverse()]) { const s = h.length; for (const i of pass) { while (h.length >= s + 2 && G.s2(P[h[h.length - 2]], P[h[h.length - 1]], P[i]) <= 0) h.pop(); h.push(i); } h.pop(); }
    return h;
  },
  poly(P) { let s = 0; for (let i = 0; i < P.length; i++) { const a = P[i], b = P[(i + 1) % P.length]; s += a[0] * b[1] - a[1] * b[0]; } return Math.abs(s) / 2; },
  onSeg(p, a, b) { const dx = b[0] - a[0], dy = b[1] - a[1], t = Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy))); return [a[0] + t * dx, a[1] + t * dy]; }
};

/* ---------- containers, in a 1000 x 900 drawing ---------- */
const TRI = [[50, 850], [950, 850], [500, 70.6]];
const SHAPES = {
  triangle: { path: `M${TRI.map(p => p.join()).join("L")}Z`, area: G.area(...TRI), map: ([x, y]) => [0, 1].map(k => TRI[0][k] + x * (TRI[1][k] - TRI[0][k]) + y * (TRI[2][k] - TRI[0][k])),
    clamp(p) { const s = [[0, 1], [1, 2], [2, 0]]; if (s.every(([i, j]) => G.s2(TRI[i], TRI[j], p) <= 0)) return p; let b, d = 1e18; for (const [i, j] of s) { const q = G.onSeg(p, TRI[i], TRI[j]), e = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2; if (e < d) { d = e; b = q; } } return b; } },
  square: { path: "M100 50H900V850H100Z", area: 640000, map: ([x, y]) => [100 + 800 * x, 850 - 800 * y], clamp: p => [Math.max(100, Math.min(900, p[0])), Math.max(50, Math.min(850, p[1]))] },
  disk: { path: "M85 450a415 415 0 1 0 830 0a415 415 0 1 0-830 0Z", area: Math.PI * 415 ** 2, map: ([x, y]) => [500 + 415 * x, 450 - 415 * y], clamp(p) { const x = p[0] - 500, y = p[1] - 450, r = Math.hypot(x, y); return r <= 415 ? p : [500 + x * 415 / r, 450 + y * 415 / r]; } },
  hull: { path: "", area: 0, clamp: p => [Math.max(40, Math.min(960, p[0])), Math.max(40, Math.min(860, p[1]))] }
};
SHAPES.anchored = SHAPES.triangle;
function placeHull(P) { // fit the points into the drawing; ratios of areas do not change
  const X = P.map(p => p[0]), Y = P.map(p => p[1]), x0 = Math.min(...X), x1 = Math.max(...X), y0 = Math.min(...Y), y1 = Math.max(...Y), s = Math.min(840 / (x1 - x0), 760 / (y1 - y0));
  return P.map(p => [500 + s * (p[0] - (x0 + x1) / 2), 450 - s * (p[1] - (y0 + y1) / 2)]);
}
const screenPts = e => e.container === "hull" ? placeHull(e.points) : e.points.map(SHAPES[e.container].map);

/* score = smallest triangle / container; list = triangles, smallest first */
function look(P, container, T) {
  let min = 1e18; const A = T.map(t => { const a = G.area(P[t[0]], P[t[1]], P[t[2]]); if (a < min) min = a; return a; });
  const H = container === "hull" ? G.hull(P) : null, box = H ? G.poly(H.map(i => P[i])) : SHAPES[container].area;
  return { min, A, H, box, score: box > 0 ? min / box : 0 };
}

/* one step uphill for the smallest triangle (soft minimum), returns new points */
function climb(P, container, T, fixed, f, size) { // f runs from 0 to 1, size = area of the best smallest triangle
  const tau = size * 10 ** (-.1 - 3.6 * f), step = 14 * 10 ** (-3.6 * f), shake = f < .6 ? 10 * (1 - f / .6) ** 2 : 0;
  const L = look(P, container, T), g = P.map(() => [0, 0]); let W = 0;
  T.forEach((t, k) => {
    const w = Math.exp((L.min - L.A[k]) / tau); if (w < 1e-7) return; W += w;
    const [a, b, c] = t.map(i => P[i]), s = Math.sign(G.s2(a, b, c)) || 1;
    [[t[0], b, c], [t[1], c, a], [t[2], a, b]].forEach(([i, u, v]) => { g[i][0] += w * s * (u[1] - v[1]) / 2; g[i][1] += w * s * (v[0] - u[0]) / 2; });
  });
  if (L.H) { const h = L.H, r = L.min / L.box * W; h.forEach((i, k) => { const u = P[h[(k + 1) % h.length]], v = P[h[(k + h.length - 1) % h.length]], o = Math.sign(G.s2(P[h[0]], P[h[1]], P[h[2]])) || 1; g[i][0] -= r * o * (u[1] - v[1]) / 2; g[i][1] -= r * o * (v[0] - u[0]) / 2; }); }
  let m = 0; g.forEach((v, i) => { if (!fixed.has(i)) m = Math.max(m, Math.hypot(...v)); }); if (!m) return P;
  return P.map((p, i) => fixed.has(i) ? p : SHAPES[container].clamp([p[0] + step * g[i][0] / m + shake * (Math.random() - .5), p[1] + step * g[i][1] / m + shake * (Math.random() - .5)]));
}

/* ---------- taking hold of things, with a mouse or a finger ----------
   hit(x, y, finger) says whether something is there; only then is the page kept from scrolling. x, y are pixels inside el. */
const TOUCH = matchMedia("(pointer:coarse)").matches;
function handle(el, { hit, start, move, end }) {
  let id = null; const xy = e => { const b = el.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; };
  el.addEventListener("touchstart", e => { if (e.cancelable && (id !== null || hit(...xy(e.touches[0]), true))) e.preventDefault(); }, { passive: false });
  el.addEventListener("touchmove", e => { if (e.cancelable && id !== null) e.preventDefault(); }, { passive: false });
  el.addEventListener("pointerdown", e => { const f = e.pointerType === "touch"; if (id !== null || !e.isPrimary || e.button || !hit(...xy(e), f)) return; id = e.pointerId; try { el.setPointerCapture(id); } catch { } if (!f) e.preventDefault(); start(...xy(e), f); });
  el.addEventListener("pointermove", e => { if (e.pointerId === id) move(...xy(e)); });
  const up = e => { if (e.pointerId !== id) return; id = null; end(); };
  for (const k of ["pointerup", "pointercancel", "lostpointercapture"]) el.addEventListener(k, up);
}
const nearest = (Q, x, y, reach) => { let k = -1; Q.forEach((q, i) => { if (!q) return; const d = Math.hypot(q[0] - x, q[1] - y); if (d < reach) { reach = d; k = i; } }); return k; };

/* ---------- the draggable board ---------- */
const TINT = ["#ff3d62", "#ffd400", "#59d2c4", "#ff9a3d", "#8fa0ff"];
class Board {
  constructor(host, opt = {}) {
    this.o = opt; host.innerHTML = `<svg viewBox="0 0 1000 900" role="group" aria-label="${esc(opt.label || "Board")}"><path class="box" fill="#fff" stroke="${INK}" stroke-width="7" stroke-linejoin="round"/><path class="hullp" fill="#fff" stroke="${INK}" stroke-width="7" stroke-linejoin="round"/><g class="tris"></g><g class="extra"></g><g class="dots"></g></svg>`;
    this.svg = host.firstElementChild; this.q = s => this.svg.querySelector(s); if (opt.still) return;
    const u = () => 1000 / this.svg.getBoundingClientRect().width, near = (x, y, f) => { const m = u(); return nearest(this.P.map((p, i) => this.fixed.has(i) ? null : [p[0] / m, p[1] / m]), x, y, f ? 64 : 30); };
    handle(this.svg, {
      hit: (x, y, f) => near(x, y, f) >= 0,
      start: (x, y, f) => { const i = this.held = near(x, y, f), m = u(); this.off = [this.P[i][0] - m * x, this.P[i][1] - m * y]; this.D[i].focus({ preventScroll: true }); this.D[i].classList.add("held"); this.o.grab?.(i); },
      move: (x, y) => { const m = u(); this.move(this.held, [m * x + this.off[0], m * y + this.off[1]]); },
      end: () => { const i = this.held; this.held = null; this.D[i]?.classList.remove("held"); this.o.drop?.(i); }
    });
  }
  load(P, container, fixed = [], keys = true) {
    this.P = P.map(p => [...p]); this.c = container; this.fixed = new Set(fixed); this.T = G.triples(P.length);
    this.q(".box").setAttribute("d", SHAPES[container].path); this.q(".box").style.display = container === "hull" ? "none" : ""; this.q(".hullp").style.display = container === "hull" ? "" : "none";
    const g = this.q(".dots"), r = this.o.r || 17; g.innerHTML = "";
    this.D = this.P.map((p, i) => {
      const d = document.createElementNS("http://www.w3.org/2000/svg", "g"), pin = this.fixed.has(i), still = this.o.still;
      d.setAttribute("class", still ? "" : pin ? "pin" : "dot");
      d.innerHTML = still ? `<circle class="face" r="${r}" fill="${INK}"/>` : pin ? `<rect class="face" x="-15" y="-15" width="30" height="30" rx="5" fill="${INK}"/>` : `<circle class="halo" r="46" fill="transparent"/><circle class="face" r="${r + 5}" fill="${BLUE}" stroke="#fff" stroke-width="6"/>`;
      if (!still && !pin && keys) { d.setAttribute("tabindex", "0"); d.setAttribute("role", "button"); d.setAttribute("aria-label", `Dot ${i + 1}. Use the arrow keys to move it.`); this.wire(d, i); }
      g.append(d); return d;
    });
    this.draw();
  }
  wire(d, i) {
    d.addEventListener("keydown", e => { const k = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[e.key]; if (!k) return; e.preventDefault(); this.o.grab?.(i); const s = e.shiftKey ? 2 : 10; this.move(i, [this.P[i][0] + s * k[0], this.P[i][1] + s * k[1]]); this.o.drop?.(i); });
  }
  move(i, p) { this.P[i] = SHAPES[this.c].clamp(p); this.draw(); }
  set(P) { this.P = P.map(p => [...p]); this.draw(); }
  draw() {
    const P = this.P, L = this.L = look(P, this.c, this.T), g = this.q(".tris");
    if (L.H) this.q(".hullp").setAttribute("d", "M" + L.H.map(i => P[i].map(v => v.toFixed(1)).join()).join("L") + "Z");
    const near = this.o.near ?? 0.12, show = [];
    this.T.forEach((t, k) => { const r = L.min > 0 ? L.A[k] / L.min - 1 : 0; if (r <= near) show.push([r, t]); });
    show.sort((a, b) => b[0] - a[0]);
    g.innerHTML = show.slice(-40).map(([r, t], k, all) => {
      const last = k === all.length - 1, tie = r < (this.o.tie ?? 0.004), col = this.o.color ? this.o.color(t, r, last) : last || tie ? PINK : "#aab4ff", op = this.o.color ? .62 : last ? .95 : tie ? .5 : .42 * (1 - r / near) + .08;
      return `<path class="t" d="M${t.map(i => P[i].map(v => v.toFixed(1)).join()).join("L")}Z" fill="${col}" fill-opacity="${op.toFixed(2)}" stroke="${last || tie || this.o.color ? col : "none"}" stroke-width="4" stroke-linejoin="round"/>`;
    }).join("");
    this.D.forEach((d, i) => d.setAttribute("transform", `translate(${P[i][0].toFixed(1)} ${P[i][1].toFixed(1)})`));
    this.o.change?.(this);
  }
}

/* small still picture of an arrangement */
function picture(e, dots = 15) {
  const P = screenPts(e), box = e.container === "hull" ? "M" + G.hull(P).map(i => P[i].map(v => v.toFixed(1)).join()).join("L") + "Z" : SHAPES[e.container].path;
  return `<svg viewBox="0 0 1000 900" aria-hidden="true"><path d="${box}" fill="#fff" stroke="${INK}" stroke-width="${dots > 20 ? 14 : 9}" stroke-linejoin="round"/>${e.ties.map((t, k) => `<path class="t" d="M${t.map(i => P[i].map(v => v.toFixed(1)).join()).join("L")}Z" fill="${[PINK, BLUE, "#ff9a3d", "#19b5a0"][k % 4]}" fill-opacity=".34"/>`).join("")}${P.map(p => `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="${dots}" fill="${INK}"/>`).join("")}</svg>`;
}

/* ---------- sound: pitch follows the score ---------- */
const Snd = {
  on: false, ctx: null, osc: null, gain: null,
  toggle() { this.on = !this.on; if (this.on && !this.ctx) { this.ctx = new (window.AudioContext || window.webkitAudioContext)(); this.osc = this.ctx.createOscillator(); this.gain = this.ctx.createGain(); this.osc.type = "triangle"; this.gain.gain.value = 0; this.osc.connect(this.gain).connect(this.ctx.destination); this.osc.start(); } if (this.on) { this.ctx.resume(); this.note(523, .12); } return this.on; },
  hum(r) { if (!this.on) return; const t = this.ctx.currentTime; this.osc.frequency.setTargetAtTime(150 * 2 ** (2.6 * r), t, .03); this.gain.gain.cancelScheduledValues(t); this.gain.gain.setTargetAtTime(.09, t, .03); this.gain.gain.setTargetAtTime(0, t + .16, .09); },
  note(f, d = .3, w = 0) { if (!this.on) return; const o = this.ctx.createOscillator(), g = this.ctx.createGain(), t = this.ctx.currentTime + w; o.type = "triangle"; o.frequency.value = f; g.gain.setValueAtTime(.0001, t); g.gain.exponentialRampToValueAtTime(.16, t + .02); g.gain.exponentialRampToValueAtTime(.0001, t + d); o.connect(g).connect(this.ctx.destination); o.start(t); o.stop(t + d + .05); },
  chord() { [523, 659, 784, 1047].forEach((f, i) => this.note(f, .7, i * .09)); }
};
$("#sound").onclick = e => { const on = Snd.toggle(), b = e.currentTarget; b.setAttribute("aria-pressed", on); b.title = on ? "Turn sound off" : "Turn sound on"; };

/* ---------- helpers ---------- */
/* call step(t) with t running from 0 to 1 over ms milliseconds; stops early when alive() is false */
function run01(ms, alive, step, done) { const t0 = performance.now(); if (CALM) ms = 1; (function f() { if (!alive()) return; const t = Math.min(1, (performance.now() - t0) / ms); step(t); if (t < 1) requestAnimationFrame(f); else done?.(); })(); }
let toastT; const toast = s => { const t = $("#toast"); t.textContent = s; t.classList.add("show"); clearTimeout(toastT); toastT = setTimeout(() => t.classList.remove("show"), 3200); };
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem("smallest." + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem("smallest." + k, JSON.stringify(v)); } catch { } } };
function confetti() {
  if (CALM) return; const c = $("#confetti"), x = c.getContext("2d"), d = Math.min(2, devicePixelRatio || 1); c.width = innerWidth * d; c.height = innerHeight * d;
  const B = Array.from({ length: 90 }, (_, i) => ({ x: innerWidth * (.2 + .6 * Math.random()), y: innerHeight * .35, vx: (Math.random() - .5) * 13, vy: -6 - Math.random() * 11, r: 8 + Math.random() * 15, a: Math.random() * 6, w: (Math.random() - .5) * .3, c: [PINK, BLUE, "#fff", "#19b5a0"][i % 4] }));
  let n = 0; (function f() { x.setTransform(d, 0, 0, d, 0, 0); x.clearRect(0, 0, innerWidth, innerHeight); for (const p of B) { p.x += p.vx; p.y += p.vy; p.vy += .42; p.vx *= .985; p.a += p.w; x.save(); x.translate(p.x, p.y); x.rotate(p.a); x.fillStyle = p.c; x.beginPath(); x.moveTo(0, -p.r); x.lineTo(p.r * .87, p.r / 2); x.lineTo(-p.r * .87, p.r / 2); x.fill(); x.restore(); } if (++n < 130) requestAnimationFrame(f); else x.clearRect(0, 0, innerWidth, innerHeight); })();
}
/* canvas sized to its box; draw(ctx, w, h) */
function fit(c, draw) { const go = () => { const w = c.clientWidth, h = c.clientHeight, d = Math.min(2, devicePixelRatio || 1); if (!w) return; if (c.width !== Math.round(w * d) || c.height !== Math.round(h * d)) { c.width = Math.round(w * d); c.height = Math.round(h * d); } const x = c.getContext("2d"); x.setTransform(d, 0, 0, d, 0, 0); draw(x, w, h); }; const ro = new ResizeObserver(go); ro.observe(c); return go; }

/* ---------- 3D stage: orthographic, drag or arrow keys to turn ---------- */
class Stage3 {
  constructor(c, draw) {
    this.c = c; this.idle = .004; this.R = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; this.v = [.004, 0]; this.seen = false; this.turn(.5, -.35); this.go = fit(c, (x, w, h) => draw(x, w, h, this));
    let p = null, tip = false; this.held = () => !!p || tip;
    handle(c, {
      hit: () => true, // the whole picture belongs to the finger; the page scrolls from anywhere beside it
      start: (x, y, f) => { this.v = [0, 0]; if (this.pick?.(x, y, f)) tip = true; else p = [x, y]; },
      move: (x, y) => { if (tip) this.drag(x, y); else { const dx = (x - p[0]) / 150, dy = (y - p[1]) / 150; p = [x, y]; this.turn(dx, dy); this.v = [dx * .6, dy * .6]; } if (CALM) this.go(); },
      end: () => { p = null; if (tip) { tip = false; this.drop(); } this.go(); }
    });
    c.addEventListener("keydown", e => { const k = { ArrowLeft: [-.15, 0], ArrowRight: [.15, 0], ArrowUp: [0, -.15], ArrowDown: [0, .15] }[e.key]; if (k) { e.preventDefault(); this.v = [0, 0]; this.turn(...k); this.go(); } });
    const io = new IntersectionObserver(E => { this.seen = E[0].isIntersecting; if (this.seen && !this.run) this.loop(); }); io.observe(c);
  }
  turn(ax, ay) { const m = (A, B) => A.map(r => B[0].map((_, j) => r.reduce((s, v, k) => s + v * B[k][j], 0))), cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay); this.R = m([[1, 0, 0], [0, cy, -sy], [0, sy, cy]], m([[cx, 0, sx], [0, 1, 0], [-sx, 0, cx]], this.R)); }
  at(p) { return this.R.map(r => r[0] * p[0] + r[1] * p[1] + r[2] * p[2]); }
  loop() { if (!this.seen) { this.run = false; return; } this.run = true; if (!this.held()) { if (!CALM) { this.turn(...this.v); this.v[1] *= .95; this.v[0] += (this.idle - this.v[0]) * .03; } } this.go(); if (!CALM || this.tick) requestAnimationFrame(() => this.loop()); else this.run = false; }
}

/* true edges of the convex hull of points in space */
const cross3 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], sub3 = (a, b) => a.map((v, i) => v - b[i]), dot3 = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
function hullEdges(P, tol = 1e-7) {
  const E = new Map(); for (const [i, j, k] of G.triples(P.length)) { let N = cross3(sub3(P[j], P[i]), sub3(P[k], P[i])); const l = Math.hypot(...N); if (l < 1e-9) continue; N = N.map(v => v / l); let mx = 0, mn = 0; for (const p of P) { const s = dot3(N, sub3(p, P[i])); if (s > mx) mx = s; if (s < mn) mn = s; if (mx > tol && mn < -tol) break; } if (mx > tol && mn < -tol) continue; if (mx > tol) N = N.map(v => -v); for (const [a, b] of [[i, j], [j, k], [i, k]]) { const K = a + "," + b; E.has(K) || E.set(K, []); if (!E.get(K).some(M => dot3(M, N) > 1 - tol)) E.get(K).push(N); } }
  return [...E].filter(([, N]) => N.length > 1).map(([k]) => k.split(",").map(Number));
}

/* ---------- rooms in the top bar ---------- */
function buildNav() {
  const rooms = $$("[data-room]").filter(s => !s.hidden); $("#nav").innerHTML = rooms.map(s => `<a href="#${s.id}">${esc(s.dataset.room)}</a>`).join("");
  const A = $$("#nav a"), io = new IntersectionObserver(E => { for (const e of E) if (e.isIntersecting) { const i = rooms.indexOf(e.target); A.forEach((a, k) => { a.classList.toggle("on", k === i); if (k === i) a.setAttribute("aria-current", "true"); else a.removeAttribute("aria-current"); }); const n = $("#nav"), a = A[i]; n.scrollTo({ left: a.offsetLeft - n.offsetLeft - n.clientWidth / 2 + a.offsetWidth / 2 }); } }, { rootMargin: "-45% 0px -50% 0px" });
  rooms.forEach(r => io.observe(r));
}
$$("[data-cite]").forEach(p => { const c = (DATA.cite || {})[p.dataset.cite]; if (c) p.innerHTML = "Source: " + c.map(k => `${esc(k.title)}, ${doi(k.doi)}`).join("; "); });
