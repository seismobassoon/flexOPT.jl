// ---- v2: travel-time tomography (field-trip game and real picks) ----
//  forward : eikonal |∇T| = s by fast sweeping (Zhao 2005), first order, on a fine grid
//  rays    : traced back from each receiver down -∇T to the source
//  inverse : slowness on coarse cells, damped + smoothed least squares (CGLS), repeated with new
//            rays (nonlinear). All lengths in km, times in s, speeds in km/s.
const TOMO = {};
{
  const INF = 1e30;

  // grid: {nx, nz, h, s:Float64Array slowness (INF where blocked)}
  TOMO.eikonal = function (g, sx, sz) {
    const { nx, nz, h, s } = g, T = new Float64Array(nx * nz).fill(INF);
    const fi = sx / h - 0.5, fj = sz / h - 0.5, i0 = Math.round(fi), j0 = Math.round(fj);
    for (let j = Math.max(0, j0 - 2); j <= Math.min(nz - 1, j0 + 2); j++)
      for (let i = Math.max(0, i0 - 2); i <= Math.min(nx - 1, i0 + 2); i++) {
        const k = i + j * nx; if (s[k] >= INF) continue;
        const ss = s[Math.min(nx - 1, Math.max(0, i0)) + Math.min(nz - 1, Math.max(0, j0)) * nx];
        T[k] = Math.hypot(i - fi, j - fj) * h * (ss < INF ? ss : s[k]);
      }
    const upd = (i, j) => {
      const k = i + j * nx, f = s[k] * h; if (s[k] >= INF) return 0;
      const a = Math.min(i > 0 ? T[k - 1] : INF, i < nx - 1 ? T[k + 1] : INF);
      const b = Math.min(j > 0 ? T[k - nx] : INF, j < nz - 1 ? T[k + nx] : INF);
      let t;
      if (Math.abs(a - b) >= f) t = Math.min(a, b) + f; else t = 0.5 * (a + b + Math.sqrt(2 * f * f - (a - b) ** 2));
      if (t < T[k]) { const d = T[k] - t; T[k] = t; return d; } return 0;
    };
    for (let it = 0; it < 8; it++) {
      let ch = 0;
      for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) ch = Math.max(ch, upd(i, j));
      for (let j = 0; j < nz; j++) for (let i = nx - 1; i >= 0; i--) ch = Math.max(ch, upd(i, j));
      for (let j = nz - 1; j >= 0; j--) for (let i = 0; i < nx; i++) ch = Math.max(ch, upd(i, j));
      for (let j = nz - 1; j >= 0; j--) for (let i = nx - 1; i >= 0; i--) ch = Math.max(ch, upd(i, j));
      if (ch < 1e-9) break;
    }
    return T;
  };

  // bilinear value at (x, z) km, ignoring blocked (INF) corners
  TOMO.sample = function (g, A, x, z) {
    const nx = g.nx, fx = Math.min(nx - 1.001, Math.max(0, x / g.h - 0.5)), fz = Math.min(g.nz - 1.001, Math.max(0, z / g.h - 0.5));
    const i = fx | 0, j = fz | 0, u = fx - i, v = fz - j, k = i + j * nx;
    const a = A[k], b = A[k + 1], c = A[k + nx], d = A[k + nx + 1];
    if (a < 1e29 && b < 1e29 && c < 1e29 && d < 1e29) return (1 - u) * (1 - v) * a + u * (1 - v) * b + (1 - u) * v * c + u * v * d;
    let sw = 0, sv = 0;
    if (a < 1e29) { const w = (1 - u) * (1 - v); sw += w; sv += w * a; }
    if (b < 1e29) { const w = u * (1 - v); sw += w; sv += w * b; }
    if (c < 1e29) { const w = (1 - u) * v; sw += w; sv += w * c; }
    if (d < 1e29) { const w = u * v; sw += w; sv += w * d; }
    return sw > 0 ? sv / sw : INF;
  };

  // ray from receiver back to source: list of points [x, z]
  TOMO.ray = function (g, T, sx, sz, rx, rz) {
    const { h } = g, ds = 0.4 * h, maxN = 6 * (g.nx + g.nz);
    // start from the nearest cell centre row/column: a point on the very edge (z = 0) would see no vertical gradient
    const cx = v => Math.min((g.nx - 0.5) * h, Math.max(0.5 * h, v)), cz = v => Math.min((g.nz - 0.5) * h, Math.max(0.5 * h, v));
    let x = cx(rx), z = cz(rz); const pts = [[rx, rz], [x, z]];
    for (let n = 0; n < maxN; n++) {
      if (Math.hypot(x - sx, z - sz) < 1.5 * h) break;
      const e = 0.5 * h;
      let gx = TOMO.sample(g, T, x + e, z) - TOMO.sample(g, T, x - e, z), gz = TOMO.sample(g, T, x, z + e) - TOMO.sample(g, T, x, z - e);
      if (!Number.isFinite(gx) || !Number.isFinite(gz) || Math.abs(gx) > INF / 1e3 || Math.abs(gz) > INF / 1e3) break;
      const L = Math.hypot(gx, gz); if (L === 0) break;
      x -= ds * gx / L; z -= ds * gz / L; pts.push([x, z]);
    }
    pts.push([sx, sz]);
    return pts;
  };

  // model on coarse cells -> slowness on the fine grid (bilinear between cell centres), blocked where mask is 0
  TOMO.fineSlowness = function (g, c, vel, mask) {
    const { nx, nz, h } = g, s = new Float64Array(nx * nz);
    for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) {
      const k = i + j * nx; if (!mask[k]) { s[k] = INF; continue; }
      const fx = Math.min(c.nx - 1, Math.max(0, ((i + 0.5) * h) / c.h - 0.5)), fz = Math.min(c.nz - 1, Math.max(0, ((j + 0.5) * h) / c.h - 0.5));
      const a = Math.floor(fx), b = Math.floor(fz), u = fx - a, v = fz - b, a1 = Math.min(c.nx - 1, a + 1), b1 = Math.min(c.nz - 1, b + 1);
      const val = (1 - u) * (1 - v) * vel[a + b * c.nx] + u * (1 - v) * vel[a1 + b * c.nx] + (1 - u) * v * vel[a + b1 * c.nx] + u * v * vel[a1 + b1 * c.nx];
      s[k] = 1 / val;
    }
    return s;
  };

  // travel times (and rays) for all data in a fine slowness grid
  TOMO.forward = function (g, data, withRays) {
    const out = { t: new Float64Array(data.length), rays: withRays ? [] : null };
    const shots = new Map();
    data.forEach((d, n) => { const key = d.sx + ',' + d.sz; if (!shots.has(key)) shots.set(key, []); shots.get(key).push(n); });
    for (const idx of shots.values()) {
      const d0 = data[idx[0]], T = TOMO.eikonal(g, d0.sx, d0.sz);
      for (const n of idx) { const d = data[n]; out.t[n] = TOMO.sample(g, T, d.rx, d.rz); if (withRays) out.rays[n] = TOMO.ray(g, T, d.sx, d.sz, d.rx, d.rz); }
    }
    return out;
  };

  // best 1-D start model v(z) = v0 + k z (z below the local surface) for surface data, by grid search
  // with the analytic travel time of a linear gradient: t = arccosh(1 + k² x² / (2 v0²)) / k
  TOMO.gradientStart = function (data) {
    const X = data.map(d => Math.hypot(d.rx - d.sx, d.rz - d.sz)), app = data.map((d, n) => X[n] / d.t).filter(Number.isFinite).sort((a, b) => a - b);
    const vlo = app[0] || 1, vhi = app[app.length - 1] || 2, xmax = Math.max(...X);
    let best = { v0: app[app.length >> 1], k: 0, e: Infinity };
    for (let a = 0; a <= 24; a++) for (let b = 0; b <= 24; b++) {
      const v0 = vlo * (0.5 + 0.6 * a / 24), k = (b / 24) * 8 * vhi / Math.max(xmax, 1e-6);
      let e = 0;
      for (let n = 0; n < data.length; n++) { const t = k > 1e-9 ? Math.acosh(1 + k * k * X[n] * X[n] / (2 * v0 * v0)) / k : X[n] / v0; e += (t - data[n].t) ** 2; }
      if (e < best.e) best = { v0, k, e };
    }
    return best;
  };

  // CGLS for  min |A x - b|²  with A given by rows (sparse: [[col, val], ...])
  function cgls(rows, b, ncol, iters) {
    const x = new Float64Array(ncol), r = Float64Array.from(b), s = new Float64Array(ncol);
    const At = (v, out) => { out.fill(0); rows.forEach((row, i) => { const vi = v[i]; if (vi) for (const [c, a] of row) out[c] += a * vi; }); return out; };
    const Ax = (v, out) => { rows.forEach((row, i) => { let q = 0; for (const [c, a] of row) q += a * v[c]; out[i] = q; }); return out; };
    At(r, s); const p = Float64Array.from(s), q = new Float64Array(rows.length);
    let gam = s.reduce((a, v) => a + v * v, 0);
    for (let k = 0; k < iters && gam > 1e-30; k++) {
      Ax(p, q); const qq = q.reduce((a, v) => a + v * v, 0); if (!qq) break;
      const al = gam / qq;
      for (let i = 0; i < ncol; i++) x[i] += al * p[i];
      for (let i = 0; i < rows.length; i++) r[i] -= al * q[i];
      At(r, s); const g2 = s.reduce((a, v) => a + v * v, 0), be = g2 / gam; gam = g2;
      for (let i = 0; i < ncol; i++) p[i] = s[i] + be * p[i];
    }
    return x;
  }

  /*
   invert({ g, mask, data:[{sx,sz,rx,rz,t}], c:{nx,nz,h}, v0, iters, smooth, onStep })
   unknowns: slowness of each coarse cell. Each iteration: rays in the current model, then solve
     [ G ; λ L ; μ I ] Δs = [ t_obs − t_pred ; −λ L s ; 0 ]   (smooth total model, small damping)
  */
  TOMO.invert = function (o) { const it = TOMO.inverter(o); let r; while (!(r = it.next()).done); return r.value; };
  TOMO.inverter = function* (o) {
    const { g, mask, data, c } = o, nc = c.nx * c.nz;
    const vel = new Float64Array(nc).fill(o.v0), cellMask = new Uint8Array(nc);
    if (o.k) for (let j = 0; j < c.nz; j++) for (let i = 0; i < c.nx; i++) {     // v0 + k × depth below the surface
      const top = o.surface ? o.surface((i + 0.5) * c.h) : 0; vel[i + j * c.nx] = o.v0 + o.k * Math.max(0, (j + 0.5) * c.h - top); }
    for (let j = 0; j < g.nz; j++) for (let i = 0; i < g.nx; i++) if (mask[i + j * g.nx]) {
      const a = Math.min(c.nx - 1, Math.floor((i + 0.5) * g.h / c.h)), b = Math.min(c.nz - 1, Math.floor((j + 0.5) * g.h / c.h)); cellMask[a + b * c.nx] = 1; }
    const hist = [];
    let fw, cover = new Float64Array(nc);
    for (let it = 0; it < (o.iters || 6); it++) {
      fw = TOMO.forward(Object.assign({}, g, { s: TOMO.fineSlowness(g, c, vel, mask) }), data, true);
      const rows = [], b = [];
      let rms = 0; cover = new Float64Array(nc);
      data.forEach((d, n) => {
        const pts = fw.rays[n], row = new Map();
        for (let k = 1; k < pts.length; k++) {
          const [x0, z0] = pts[k - 1], [x1, z1] = pts[k], L = Math.hypot(x1 - x0, z1 - z0), m = Math.max(1, Math.ceil(4 * L / c.h));
          for (let p = 0; p < m; p++) {            // split long segments across the cells they cross
            const f = (p + 0.5) / m, x = x0 + f * (x1 - x0), z = z0 + f * (z1 - z0);
            const a = Math.min(c.nx - 1, Math.max(0, Math.floor(x / c.h))), bb = Math.min(c.nz - 1, Math.max(0, Math.floor(z / c.h)));
            const q = a + bb * c.nx; row.set(q, (row.get(q) || 0) + L / m); cover[q] += L / m;
          }
        }
        const w = 1 / (d.err || o.err || 1e-3);
        rows.push([...row].map(([q, L]) => [q, L * w])); const res = d.t - fw.t[n]; b.push(res * w); rms += res * res;
      });
      rms = Math.sqrt(rms / data.length); hist.push(rms);
      yield { it, rms, vel, cover, rays: fw.rays, pred: fw.t };
      // regularization rows: λ (s_i − s_j) between neighbours, μ s_i (on the update)
      // λ ~ typical column norm of G (ray length per cell × data weight × √rays per covered cell)
      let ncov = 0; for (let q = 0; q < nc; q++) if (cover[q] > 0) ncov++;
      const s = Array.from(vel, v => 1 / v), lam = (o.smooth ?? 1) * c.h / (o.err || 1e-3) * Math.sqrt(data.length / Math.max(1, ncov)), mu = 0.05 * lam;
      for (let j = 0; j < c.nz; j++) for (let i = 0; i < c.nx; i++) {
        const q = i + j * c.nx; if (!cellMask[q]) { rows.push([[q, 1e3 * lam]]); b.push(0); continue; }
        for (const [di, dj] of [[1, 0], [0, 1]]) { const i2 = i + di, j2 = j + dj; if (i2 >= c.nx || j2 >= c.nz) continue; const q2 = i2 + j2 * c.nx; if (!cellMask[q2]) continue;
          rows.push([[q, lam], [q2, -lam]]); b.push(-lam * (s[q] - s[q2])); }
        rows.push([[q, mu]]); b.push(0);
      }
      const ds = cgls(rows, b, nc, 80);
      let mr = 0; for (let q = 0; q < nc; q++) if (cellMask[q]) mr = Math.max(mr, Math.abs(ds[q]) / s[q]);
      if (mr > 0.3) for (let q = 0; q < nc; q++) ds[q] *= 0.3 / mr;       // at most ±30 % per round (no overshoot)
      for (let q = 0; q < nc; q++) if (cellMask[q]) { const sn = Math.min(1 / (0.25 * o.v0), Math.max(1 / (8 * o.v0), s[q] + ds[q])); vel[q] = 1 / sn; }
    }
    fw = TOMO.forward(Object.assign({}, g, { s: TOMO.fineSlowness(g, c, vel, mask) }), data, true);
    let rms = 0; data.forEach((d, n) => { rms += (d.t - fw.t[n]) ** 2; }); hist.push(Math.sqrt(rms / data.length));
    return { vel, cellMask, cover, pred: fw.t, rays: fw.rays, hist };
  };
}
