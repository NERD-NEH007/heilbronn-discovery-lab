"use strict";
/* The arithmetic behind the three worlds you can bend: points in space, spots on a globe, lines through space.
   Each world has: shares(X, T) = the size of every small piece as a share of the whole; step(X, T, beta, h) = one
   uphill step on a softened version of the smallest share. Floating point: for play, never for proof. */
const Climb = (() => {
  const cr = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], dt = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], sb = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const subsets = (n, k) => { const R = [], go = (s, c) => { if (c.length === k) { R.push(c); return; } for (let i = s; i < n; i++) go(i + 1, [...c, i]); }; go(0, []); return R; };
  /* turn X so that its spread is the same in every direction (the shares do not change) */
  function white(X) {
    const gram = F => { const g = [0, 0, 0, 0, 0, 0]; for (const [a, b, c] of F) { g[0] += a * a; g[1] += a * b; g[2] += a * c; g[3] += b * b; g[4] += b * c; g[5] += c * c; } return g; };
    let g = gram(X), s = Math.sqrt(3 / (g[0] + g[3] + g[5])), F = X.map(v => v.map(z => z * s));
    for (let k = 0; k < 60; k++) { g = gram(F); if (Math.abs(g[0] - 1) + Math.abs(g[3] - 1) + Math.abs(g[5] - 1) + Math.abs(g[1]) + Math.abs(g[2]) + Math.abs(g[4]) < 1e-11) break; F = F.map(([a, b, c]) => [1.5 * a - .5 * (g[0] * a + g[1] * b + g[2] * c), 1.5 * b - .5 * (g[1] * a + g[3] * b + g[4] * c), 1.5 * c - .5 * (g[2] * a + g[4] * b + g[5] * c)]); }
    return F;
  }
  const soft = (p, beta) => { const m = Math.min(...p) || 1e-300, w = p.map(v => Math.exp(-beta * Math.log((v || 1e-300) / m))), Z = w.reduce((a, b) => a + b, 0); return w.map(v => v / Z); };
  const push = (X, g, h) => { const M = Math.max(...g.map(v => Math.hypot(...v))) || 1; return X.map((v, i) => v.map((z, k) => z + h * g[i][k] / M)); };

  const lines = {
    subsets: n => subsets(n, 3), white,
    shares(F, T) { const d = T.map(([i, j, k]) => dt(F[i], cr(F[j], F[k])) ** 2), S = d.reduce((a, b) => a + b, 0); return d.map(v => v / S); },
    step(F, T, beta, h) {
      const d = T.map(([i, j, k]) => dt(F[i], cr(F[j], F[k]))), p = d.map(v => v * v), w = soft(p, beta), g = F.map(() => [0, 0, 0]);
      T.forEach(([i, j, k], t) => { const c = (w[t] - p[t]) / (d[t] || 1e-150), put = (a, v) => { for (let q = 0; q < 3; q++) g[a][q] += c * v[q]; }; put(i, cr(F[j], F[k])); put(j, cr(F[k], F[i])); put(k, cr(F[i], F[j])); });
      return white(push(F, g, h));
    }
  };

  /* faces of the convex hull, each ordered so that it looks outward; a fixed hair of jitter keeps faces triangular */
  const JIT = Array.from({ length: 16 }, (_, i) => [Math.sin(12.9 * i + 1) * 1e-8, Math.sin(78.2 * i + 2) * 1e-8, Math.sin(37.7 * i + 3) * 1e-8]);
  function faces(X) {
    const P = X.map((p, i) => p.map((z, k) => z + JIT[i][k])), R = [], n = P.length;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) { const N = cr(sb(P[j], P[i]), sb(P[k], P[i])), c = dt(N, P[i]); let up = false, dn = false; for (let q = 0; q < n && !(up && dn); q++) if (q !== i && q !== j && q !== k) { if (dt(N, P[q]) > c) up = true; else dn = true; } if (up && dn) continue; R.push(up ? [i, k, j] : [i, j, k]); }
    return R;
  }
  const center = X => { const c = [0, 1, 2].map(k => X.reduce((s, p) => s + p[k], 0) / X.length); return X.map(p => sb(p, c)); };
  const unit = X => { const m = Math.max(...X.map(p => Math.hypot(...p))); return X.map(p => p.map(z => z / m)); };
  const solids = {
    subsets: n => subsets(n, 4), white: X => unit(white(center(X))),
    shares(X, T) { const V = faces(X).reduce((s, [a, b, c]) => s + dt(X[a], cr(X[b], X[c])), 0); return T.map(([i, j, k, l]) => Math.abs(dt(sb(X[j], X[i]), cr(sb(X[k], X[i]), sb(X[l], X[i])))) / V); },
    step(X, T, beta, h) {
      const Fc = faces(X), V = Fc.reduce((s, [a, b, c]) => s + dt(X[a], cr(X[b], X[c])), 0), v = T.map(([i, j, k, l]) => dt(sb(X[j], X[i]), cr(sb(X[k], X[i]), sb(X[l], X[i])))), w = soft(v.map(Math.abs), beta), g = X.map(() => [0, 0, 0]), put = (a, c, u) => { for (let q = 0; q < 3; q++) g[a][q] += c * u[q]; };
      T.forEach(([i, j, k, l], t) => { if (w[t] < 1e-12) return; const a = sb(X[j], X[i]), b = sb(X[k], X[i]), c = sb(X[l], X[i]), f = w[t] / (v[t] || 1e-150), A = cr(b, c), B = cr(c, a), C = cr(a, b); put(j, f, A); put(k, f, B); put(l, f, C); put(i, -f, [A[0] + B[0] + C[0], A[1] + B[1] + C[1], A[2] + B[2] + C[2]]); });
      for (const [a, b, c] of Fc) { put(a, -1 / V, cr(X[b], X[c])); put(b, -1 / V, cr(X[c], X[a])); put(c, -1 / V, cr(X[a], X[b])); }
      return solids.white(push(X, g, h));
    }
  };

  /* complex arrows [a, b] with a, b = [re, im], and the spots they stand for */
  const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], cj = a => [a[0], -a[1]], ab2 = a => a[0] * a[0] + a[1] * a[1];
  const minor = (f, g) => { const p = mul(f[0], g[1]), q = mul(f[1], g[0]); return [p[0] - q[0], p[1] - q[1]]; };
  const globe = {
    subsets: n => subsets(n, 2),
    spinor(u, w) { const r = Math.sqrt(w), c = Math.sqrt(Math.max(0, (1 + u[2]) / 2)), s = Math.sqrt(Math.max(0, (1 - u[2]) / 2)), p = Math.atan2(u[1], u[0]); return [[r * c, 0], [r * s * Math.cos(p), r * s * Math.sin(p)]]; },
    weight: f => ab2(f[0]) + ab2(f[1]),
    spot(f) { const w = ab2(f[0]) + ab2(f[1]), m = mul(cj(f[0]), f[1]); return [2 * m[0] / w, 2 * m[1] / w, (ab2(f[0]) - ab2(f[1])) / w]; },
    white(A) { let a = 0, d = 0, b = [0, 0]; for (const [x, y] of A) { a += ab2(x); d += ab2(y); const m = mul(x, cj(y)); b = [b[0] + m[0], b[1] + m[1]]; } const q = Math.sqrt(a * d - ab2(b)), t = Math.sqrt(a + d + 2 * q), P = (a + q) / t, D = (d + q) / t, B = [b[0] / t, b[1] / t], e = P * D - ab2(B); return A.map(([x, y]) => { const m = mul(B, y), k = mul(cj(B), x); return [[(D * x[0] - m[0]) / e, (D * x[1] - m[1]) / e], [(P * y[0] - k[0]) / e, (P * y[1] - k[1]) / e]]; }); },
    shares(F, T) { const d = T.map(([i, j]) => ab2(minor(F[i], F[j]))), S = d.reduce((a, b) => a + b, 0); return d.map(v => v / S); },
    step(F, T, beta, h) {
      const D = T.map(([i, j]) => minor(F[i], F[j])), p = D.map(ab2), w = soft(p, beta), g = F.map(() => [0, 0, 0, 0]);
      T.forEach(([i, j], t) => { const c = (w[t] - p[t]) / (p[t] || 1e-300), put = (k, l, s) => { const u = mul(cj(F[l][1]), D[t]), v = mul(cj(F[l][0]), D[t]); g[k][0] += s * c * u[0]; g[k][1] += s * c * u[1]; g[k][2] -= s * c * v[0]; g[k][3] -= s * c * v[1]; }; put(i, j, 1); put(j, i, -1); });
      const N = push(F.map(f => [...f[0], ...f[1]]), g, h); return globe.white(N.map(v => [[v[0], v[1]], [v[2], v[3]]]));
    }
  };
  const plan = f => [4 * 10 ** (3.2 * f), .03 * 10 ** (-3.6 * f)]; // how hard to look at the smallest piece, and how far to step
  return { lines, solids, globe, plan };
})();
if (typeof module !== "undefined") module.exports = Climb;
