/* Heilbronn Atlas Verify (v1, step 4). Classic script; uses window.ATLAS.
   Exact recomputation in the browser with BigInt rationals: every stored coordinate is read exactly (a fraction p/q or a
   decimal string, taken digit for digit), every triangle's doubled area is computed as an integer over a common
   denominator, and the least area, the tie set and the value are compared with the data file. The rules mirror the lab's
   independent checker: ties are the triangles within a relative 1e-12 of the least area for rational
   points (1e-30 for hull 10, 1e-20 for square 9) and 1e-35 for decimal points. This re-checks the published data; it is
   not the proof, which is in the paper. */
(function () {
  "use strict";
  const abs = x => (x < 0n ? -x : x);
  function gcd(a, b) { a = abs(a); b = abs(b); while (b) { [a, b] = [b, a % b]; } return a; }
  function parse(s) {                                   // exact rational {n, d} (d > 0) of a stored coordinate string
    s = String(s).trim();
    if (s.indexOf("/") >= 0) { const [a, b] = s.split("/"); let n = BigInt(a), d = BigInt(b); if (d < 0n) { n = -n; d = -d; } return { n, d, dec: false }; }
    const m = /^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/.exec(s);
    if (!m) throw new Error("unreadable coordinate " + s);
    const frac = m[3] || "", ex = parseInt(m[4] || "0", 10) - frac.length;
    let n = BigInt((m[2] || "0") + frac) * (m[1] === "-" ? -1n : 1n), d = 1n;
    if (ex >= 0) n *= 10n ** BigInt(ex); else d = 10n ** BigInt(-ex);
    return { n, d, dec: true };
  }
  function decimal(n, d, digits) {                      // n/d (n >= 0) to `digits` places, truncated
    const q = n / d, r = n % d, f = (r * 10n ** BigInt(digits)) / d;
    return q.toString() + "." + f.toString().padStart(digits, "0");
  }
  function hull(P) {                                    // exact monotone chain on integer points
    const det = (p, q, r) => (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    const idx = P.map((_, i) => i).sort((a, b) => (P[a][0] < P[b][0] ? -1 : P[a][0] > P[b][0] ? 1 : P[a][1] < P[b][1] ? -1 : P[a][1] > P[b][1] ? 1 : 0));
    const half = seq => { const h = []; for (const i of seq) { while (h.length >= 2 && det(P[h[h.length - 2]], P[h[h.length - 1]], P[i]) <= 0n) h.pop(); h.push(i); } return h; };
    return half(idx).slice(0, -1).concat(half(idx.slice().reverse()).slice(0, -1));
  }

  function check(e) {
    const t0 = performance.now();
    const C = e.points.map(p => [parse(p[0]), parse(p[1])]);
    const exact = C.every(p => !p[0].dec && !p[1].dec);
    let L = 1n;                                          // common denominator
    for (const p of C) for (const v of p) L = L / gcd(L, v.d) * v.d;
    const P = C.map(p => p.map(v => v.n * (L / v.d)));
    const n = P.length, A = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) {
      const v = (P[j][0] - P[i][0]) * (P[k][1] - P[i][1]) - (P[j][1] - P[i][1]) * (P[k][0] - P[i][0]);
      A.push({ t: [i, j, k], v: abs(v) });
    }
    let m = A[0].v; for (const a of A) if (a.v < m) m = a.v;
    need(m > 0n, "three collinear points");
    const relExp = e.id === "hull-10" ? 30 : e.id === "square-9" ? 20 : exact ? 12 : 35;
    const ties = A.filter(a => (a.v - m) * 10n ** BigInt(relExp) <= m).map(a => a.t);
    const key = t => t.join(",");
    const want = new Set(e.ties.map(key)), got = new Set(ties.map(key));
    const tiesOK = want.size === got.size && [...want].every(x => got.has(x));
    // value as a rational vn/vd: triangle (0,0),(1,0),(0,1): |det|; unit disk and unit square: |det|/2; own hull: |det| / hull doubled area
    let vn = m, vd = L * L, H = null;
    if (e.container === "disk" || e.container === "square") vd *= 2n;
    if (e.container === "hull") {
      H = hull(P); let s = 0n;
      for (let i = 0; i < H.length; i++) { const p = P[H[i]], q = P[H[(i + 1) % H.length]]; s += p[0] * q[1] - p[1] * q[0]; }
      vn = m; vd = abs(s);
    }
    const digits = ["triangle-8", "triangle-10", "disk-9"].indexOf(e.id) >= 0 ? 10 : 20;
    const got30 = decimal(vn, vd, 30), stored = e.value.decimal;
    const sv = parse(stored);                            // |value - stored| < 10^-digits, exactly
    const diff = abs(vn * sv.d - sv.n * vd), valueOK = diff * 10n ** BigInt(digits) < vd * sv.d;
    return { n, triangles: A.length, exact, ties: ties.length, tiesOK, hullSize: H ? H.length : null, value: got30, stored,
      digits, valueOK, relExp, ms: performance.now() - t0 };
  }
  function need(c, why) { if (!c) throw new Error(why); }

  function render() {
    const e = ATLAS.current(), box = ATLAS.$("#panel-verify"); box.textContent = "";
    if (!e) return;
    const add = (tag, cls, text) => { const x = document.createElement(tag); if (cls) x.className = cls; if (text != null) x.textContent = text; box.appendChild(x); return x; };
    add("h2", null, "Verify: " + ATLAS.titleOf(e));
    add("p", "small", ATLAS.$("#datastate").textContent);
    if (!e.points) {
      add("p", "small", "No configuration is proved optimal here, so there is nothing to recompute. The bound is proved in the paper (doi:" + e.doi + ").");
      return;
    }
    let r;
    try { r = check(e); } catch (err) { add("p", "note warn", "Check failed: " + err.message); return; }
    const dl = add("dl", "kv");
    const kv = (k, v, ok) => { const dt = document.createElement("dt"); dt.textContent = k; const dd = document.createElement("dd");
      dd.textContent = v + (ok === undefined ? "" : ok ? "  ✓" : "  ✗ MISMATCH"); dl.appendChild(dt); dl.appendChild(dd); };
    kv("Coordinates", r.exact ? "exact fractions, read exactly" : "decimal strings, read digit for digit as exact rationals");
    kv("Triangles computed", String(r.triangles) + " (integer arithmetic over a common denominator)");
    kv("Smallest triangles", r.ties + " found; the data file lists " + e.ties.length + " (within 1e-" + r.relExp + " of the least, relative)", r.tiesOK);
    if (r.hullSize) kv("Hull vertices", String(r.hullSize));
    kv("Value recomputed", r.value + "…");
    kv("Value in the data file", r.stored + " (agree to " + r.digits + " places)", r.valueOK);
    kv("Time", r.ms.toFixed(0) + " ms");
    add("p", r.tiesOK && r.valueOK ? "small" : "note warn", r.tiesOK && r.valueOK
      ? "The stored configuration has the stated least area and the stated smallest triangles. This re-checks the published data; the optimality proof is in the paper (doi:" + e.doi + ")."
      : "The recomputation does not match the data file. Please report this.");
    if (e.points_note) add("p", "small", "Stored points: " + e.points_note);
  }

  window.VERIFY = { render: render, check: check, parse: parse };
})();
