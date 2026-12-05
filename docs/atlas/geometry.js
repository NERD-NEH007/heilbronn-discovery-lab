/* Heilbronn Atlas geometry (v1). Classic script (works from file://): defines window.HG.
   Display uses doubles; exact recomputation (BigInt rationals) is in verify.js (later step). */
(function () {
  "use strict";
  function num(s) {                       // "p/q" or a decimal string -> Number (display only)
    if (typeof s === "number") return s;
    if (s.indexOf("/") >= 0) { const [a, b] = s.split("/"); return bigRatio(a, b); }
    return parseFloat(s);
  }
  function bigRatio(a, b) {              // a/b for long integer strings without losing the scale
    const A = BigInt(a), B = BigInt(b), neg = (A < 0n) !== (B < 0n);
    let x = A < 0n ? -A : A, y = B < 0n ? -B : B;
    const shift = Math.max(0, y.toString().length - 300);
    if (shift > 0) { const p = 10n ** BigInt(shift); x /= p; y /= p; }
    const v = Number(x) / Number(y);
    return neg ? -v : v;
  }
  function det(p, q, r) { return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]); }
  function minTriangle(P) {             // least |det| (doubled area) and its triple
    let m = Infinity, arg = null;
    for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) for (let k = j + 1; k < P.length; k++) {
      const v = Math.abs(det(P[i], P[j], P[k]));
      if (v < m) { m = v; arg = [i, j, k]; }
    }
    return { m: m, tri: arg };
  }
  function hull(P) {                     // indices of the convex hull, counterclockwise (monotone chain)
    const idx = P.map((_, i) => i).sort((a, b) => P[a][0] - P[b][0] || P[a][1] - P[b][1]);
    const half = seq => { const h = []; for (const i of seq) { while (h.length >= 2 && det(P[h[h.length - 2]], P[h[h.length - 1]], P[i]) <= 0) h.pop(); h.push(i); } return h; };
    const lo = half(idx), up = half(idx.slice().reverse());
    return lo.slice(0, -1).concat(up.slice(0, -1));
  }
  function area2(P, H) { let s = 0; for (let i = 0; i < H.length; i++) s += det([0, 0], P[H[i]], P[H[(i + 1) % H.length]]); return Math.abs(s); }
  // affine map sending three source points to three target points: returns f(p)
  function affineFrom(S, T) {
    const [s0, s1, s2] = S, [t0, t1, t2] = T;
    const a11 = s1[0] - s0[0], a12 = s2[0] - s0[0], a21 = s1[1] - s0[1], a22 = s2[1] - s0[1];
    const D = a11 * a22 - a12 * a21;
    const b11 = t1[0] - t0[0], b12 = t2[0] - t0[0], b21 = t1[1] - t0[1], b22 = t2[1] - t0[1];
    // M = B A^{-1}
    const i11 = a22 / D, i12 = -a12 / D, i21 = -a21 / D, i22 = a11 / D;
    const m11 = b11 * i11 + b12 * i21, m12 = b11 * i12 + b12 * i22, m21 = b21 * i11 + b22 * i21, m22 = b21 * i12 + b22 * i22;
    return p => [t0[0] + m11 * (p[0] - s0[0]) + m12 * (p[1] - s0[1]), t0[1] + m21 * (p[0] - s0[0]) + m22 * (p[1] - s0[1])];
  }
  function whiten(P, H) {               // orientation-preserving affine normalization of the hull (display only)
    const n = H.length; let mx = 0, my = 0;
    for (const i of H) { mx += P[i][0]; my += P[i][1]; } mx /= n; my /= n;
    let sxx = 0, syy = 0, sxy = 0;
    for (const i of H) { const dx = P[i][0] - mx, dy = P[i][1] - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; }
    sxx /= n; syy /= n; sxy /= n;
    const s = Math.sqrt(sxx * syy - sxy * sxy), t = Math.sqrt(sxx + syy + 2 * s);
    const r11 = (sxx + s) / t, r12 = sxy / t, r22 = (syy + s) / t, d = r11 * r22 - r12 * r12;
    const i11 = r22 / d, i12 = -r12 / d, i22 = r11 / d;
    let W = P.map(p => [i11 * (p[0] - mx) + i12 * (p[1] - my), i12 * (p[0] - mx) + i22 * (p[1] - my)]);
    const rad = Math.max(...W.map(p => Math.hypot(p[0], p[1])));
    return W.map(p => [p[0] / rad * 0.9, p[1] / rad * 0.9]);
  }
  window.HG = { num, det, minTriangle, hull, area2, affineFrom, whiten };
})();
