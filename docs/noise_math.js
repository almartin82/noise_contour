// The arithmetic behind address.html. Same model as build_address_model.R:
// per period, reading = a + b * runway term + spatially correlated part + reading error.
// The runway term weights each runway end by how busy it was in that period (M.use).
// Works in the browser (window.NoiseMath) and in node (module.exports) so it can be
// checked against the R script's numbers.
(function (root) {
  function make(M) {
    const mon = M.monitors;

    // longitude/latitude <-> Illinois East state plane feet (quadratic fit, good to about a foot here)
    function quad(c, u, v) { return c[0] + c[1] * u + c[2] * v + c[3] * u * u + c[4] * u * v + c[5] * v * v; }
    function toXY(lon, lat) {
      const u = lon - M.proj.lon0, v = lat - M.proj.lat0;
      return [quad(M.proj.fx, u, v), quad(M.proj.fy, u, v)];
    }
    function toLonLat(x, y) {
      const a = x - M.proj.x0, b = y - M.proj.y0;
      return [quad(M.proj.ux, a, b) + M.proj.lon0, quad(M.proj.vy, a, b) + M.proj.lat0];
    }

    // Runway term: distance along a runway's extended centerline counts for 1/K of distance to the side.
    // Each runway is weighted by the average daily operations over its two ends in the period:
    // M.use[kind][ym][i] = [low end, high end] for runway i. Alongside the runway the two are blended.
    const rw = M.runways.map(r => {
      const L = Math.hypot(r.bx - r.ax, r.by - r.ay);
      return Object.assign({ L, ux: (r.bx - r.ax) / L, uy: (r.by - r.ay) / L }, r);
    });
    function activeRunways(ym) { return rw.filter(r => r.from <= ym && r.to >= ym); }
    function runwayTerm(x, y, kind, ym) {
      const U = (M.use[kind] || {})[ym];
      if (!U) return NaN;
      let s = 0;
      for (let i = 0; i < rw.length; i++) {
        const r = rw[i], lo = U[i][0], hi = U[i][1];
        if (lo + hi <= 0) continue;
        const t = (x - r.ax) * r.ux + (y - r.ay) * r.uy;
        const v = Math.abs(-(x - r.ax) * r.uy + (y - r.ay) * r.ux);
        const u = Math.max(0, -t, t - r.L);
        const f = Math.min(1, Math.max(0, t / r.L));
        const d = Math.sqrt(v * v + (u / M.K) * (u / M.K)) + M.pad;
        s += (lo * (1 - f) + hi * f) / (d * d);
      }
      return 10 * Math.log10(s);
    }

    function invert(A) {   // Gauss-Jordan with partial pivoting
      const n = A.length, a = A.map((r, i) => { const e = new Array(n).fill(0); e[i] = 1; return r.concat(e); });
      for (let c = 0; c < n; c++) {
        let p = c;
        for (let r = c + 1; r < n; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r;
        if (Math.abs(a[p][c]) < 1e-12) return null;
        [a[c], a[p]] = [a[p], a[c]];
        const d = a[c][c];
        for (let k = 0; k < 2 * n; k++) a[c][k] /= d;
        for (let r = 0; r < n; r++) if (r !== c) {
          const f = a[r][c]; if (f === 0) continue;
          for (let k = 0; k < 2 * n; k++) a[r][k] -= f * a[c][k];
        }
      }
      return a.map(r => r.slice(n));
    }

    // One fitted period, cached. kind is "monthly" or "trailing".
    const cache = {};
    function period(kind, ym) {
      const key = kind + ym;
      if (key in cache) return cache[key];
      const p = M[kind][ym];
      if (!p) return (cache[key] = null);
      const v = M.vg[kind], e = M.err[kind], n = p.i.length;
      const pts = p.i.map((i, j) => ({ m: mon[i], y: p.v[j], rt: runwayTerm(mon[i].x, mon[i].y, kind, ym) }));
      const A = [];
      for (let i = 0; i < n; i++) {
        const row = new Array(n + 2);
        for (let j = 0; j < n; j++) {
          row[j] = i === j ? v.nug + v.psill + Math.pow(e[pts[i].m.airport], 2)
            : v.psill * Math.exp(-Math.hypot(pts[i].m.x - pts[j].m.x, pts[i].m.y - pts[j].m.y) / v.range);
        }
        row[n] = 1; row[n + 1] = pts[i].rt; A.push(row);
      }
      A.push(pts.map(() => 1).concat([0, 0]));
      A.push(pts.map(q => q.rt).concat([0, 0]));
      const B = invert(A);
      if (!B) return (cache[key] = null);
      const yv = pts.map(q => q.y).concat([0, 0]);
      const alpha = B.map(r => r.reduce((s, b, j) => s + b * yv[j], 0));
      const count = { ohare: 0, midway: 0 };
      pts.forEach(q => count[q.m.airport]++);
      return (cache[key] = { ym, kind, pts, B, alpha, v, n, count });
    }

    // Prediction at a point. Returns null where the period has no usable fit.
    // need: airports whose monitors must be present (the study areas the point is in).
    function predict(kind, ym, x, y, need, withWeights) {
      const P = period(kind, ym);
      if (!P || P.n < 10) return null;
      for (const a of need || []) if (P.count[a] < 5) return null;
      const k0 = P.pts.map(q => P.v.psill * Math.exp(-Math.hypot(q.m.x - x, q.m.y - y) / P.v.range));
      k0.push(1, runwayTerm(x, y, kind, ym));
      let pred = 0;
      for (let i = 0; i < k0.length; i++) pred += k0[i] * P.alpha[i];
      const out = { ym, pred, n: P.n };
      if (withWeights !== false) {
        const lam = P.B.map(r => r.reduce((s, b, j) => s + b * k0[j], 0));
        let q = 0;
        for (let i = 0; i < k0.length; i++) q += k0[i] * lam[i];
        out.se = Math.sqrt(Math.max(0, P.v.nug + P.v.psill - q));
        out.weights = P.pts.map((p, i) => ({ m: p.m, reading: p.y, w: lam[i] }));
      }
      return out;
    }

    function inside(ring, x, y) {
      let c = false;
      for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
        const a = ring[i], b = ring[j];
        if ((a[1] > y) !== (b[1] > y) && x < (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]) + a[0]) c = !c;
      }
      return c;
    }
    function areas(x, y) {
      const out = [];
      if (inside(M.boxes.ohare, x, y)) out.push("ohare");
      if (inside(M.boxes.midway, x, y)) out.push("midway");
      return out;
    }

    return { toXY, toLonLat, runwayTerm, activeRunways, period, predict, areas, inside };
  }
  if (typeof module !== "undefined" && module.exports) module.exports = make;
  else root.NoiseMath = make;
})(typeof window !== "undefined" ? window : globalThis);
