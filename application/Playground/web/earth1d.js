// ---- 1-D Earth: editable profile, SH seismograms (DSM-style, CONV3/OPT3), travel times, neutrinos ----
const E1D = {};
{
  // ------------------------------------------------------------------ profile
  // E = { name, R, dr, r[], vp[], vs[], rho[] } on nodes r_k = k·dr (km, km/s, g/cm³)
  const poly = (c, x) => c[0] + c[1] * x + c[2] * x * x + c[3] * x * x * x;
  E1D.fromZones = function (Z, name, dr = 5) {
    const R = Z[Z.length - 1][1], n = Math.round(R / dr) + 1, r = new Float64Array(n), vp = new Float64Array(n), vs = new Float64Array(n), rho = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      const rr = Math.min(R, k * dr), q = Math.min(rr, 0.995 * R);          // outer 0.5 %: layer below (no 1-km regolith)
      const z = Z.find(z => z[1] > z[0] && q >= z[0] && q <= z[1]) || Z[Z.length - 1];
      r[k] = rr; vp[k] = poly(z[2], rr / R); vs[k] = Math.max(0, poly(z[3], rr / R)); rho[k] = z[4] ? poly(z[4], rr / R) : 1.74 * vp[k] ** 0.25;
    }
    return { name, R, dr, r, vp, vs, rho };
  };
  E1D.clone = E => ({ name: E.name, R: E.R, dr: E.dr, r: E.r.slice(), vp: E.vp.slice(), vs: E.vs.slice(), rho: E.rho.slice() });
  // radius of the top of the outermost fluid region (core-mantle boundary), 0 if none
  E1D.cmb = function (E) { let top = -1; for (let k = 0; k < E.r.length; k++) if (!(E.vs[k] > 0.05)) top = k; return top < 0 ? 0 : E.r[Math.min(E.r.length - 1, top + 1)]; };
  E1D.at = function (E, key, rr) {   // linear interpolation
    const x = Math.min(E.r.length - 1.000001, Math.max(0, rr / E.dr)), i = Math.floor(x), w = x - i, a = E[key];
    return (1 - w) * a[i] + w * a[i + 1];
  };
  // smooth edit: add delta (absolute) with a cosine taper of half-width `width` km around depth d
  // brush: 'smooth' = cosine bump of half-width `width` pulled toward `value`; 'sharp' = every node within ±width/2 set to `value`
  E1D.edit = function (E, key, depth, value, width, shape = 'smooth') {
    const rc = E.R - depth, a = E[key], lo = key === 'rho' ? 0.5 : 0.3;
    for (let k = 0; k < a.length; k++) {
      const d = Math.abs(E.r[k] - rc);
      if (key === 'vs' && E.vs[k] <= 0.05) continue;                         // a liquid stays liquid
      if (shape === 'sharp') { if (d <= Math.max(width / 2, E.dr / 2)) a[k] = Math.max(lo, value); continue; }
      if (d > width) continue;
      const w = 0.5 * (1 + Math.cos(Math.PI * d / width));
      a[k] = Math.max(lo, a[k] + w * (value - a[k]));
    }
    E1D.fixVp(E, key);
  };
  E1D.fixVp = function (E, key) { if (key === 'vs') for (let k = 0; k < E.vs.length; k++) if (E.vs[k] > 0) E.vp[k] = Math.max(E.vp[k], 1.42 * E.vs[k]); };
  // a drag segment from (d0, v0) to (d1, v1): brush every node depth in between, value interpolated -> fast strokes draw zigzags
  E1D.stroke = function (E, key, d0, v0, d1, v1, width, shape) {
    const n = Math.max(1, Math.ceil(Math.abs(d1 - d0) / E.dr));
    for (let i = (n > 1 ? 1 : 0); i <= n; i++) { const f = i / n; E1D.edit(E, key, d0 + f * (d1 - d0), v0 + f * (v1 - v0), width, shape); }
  };
  // random zigzags: ± amp (fraction) layers of random thickness ~ width, between depths z0 and z1
  E1D.roughen = function (E, key, amp, width, z0 = 0, z1 = E.R, seed = Date.now()) {
    let st = seed % 2147483647 || 1; const rnd = () => (st = st * 16807 % 2147483647) / 2147483647;
    const a = E[key]; let d = z0;
    while (d < z1) { const th = width * (0.5 + rnd()), f = 1 + amp * (2 * rnd() - 1), rTop = E.R - d, rBot = E.R - Math.min(z1, d + th);
      for (let k = 0; k < a.length; k++) if (E.r[k] <= rTop && E.r[k] > rBot && !(key === 'vs' && E.vs[k] <= 0.05)) a[k] = Math.max(key === 'rho' ? 0.5 : 0.3, a[k] * f);
      d += th; }
    E1D.fixVp(E, key);
  };

  // ------------------------------------------------------------------ SH seismograms
  // toroidal equation with w = W/r:  (r⁴μ w')' + (ω²ρr⁴ − (l(l+1)−2)μr²) w = r³ F δ(r−rs)/rs² (2l+1)/(4π l(l+1))
  // (horizontal point force F at the pole along x̂; receivers along azimuth 90°: transverse = u_φ)
  // linear elements; CONV3 = consistent mass (1/6, 2/3, 1/6), OPT3 = (1/12, 5/6, 1/12) for every zeroth-order term
  E1D.sh = function (E, o) {
    const fmax = 1 / o.tmin, Tw = o.Tw, Nt = o.Nt || 1024, dt = Tw / Nt, df = 1 / Tw, wi = Math.log(50) / Tw;
    const rb = E1D.cmb(E) || 0.02 * E.R, a = E.R;
    let vsmin = Infinity; for (let k = 0; k < E.r.length; k++) if (E.r[k] >= rb && E.vs[k] > 0) vsmin = Math.min(vsmin, E.vs[k]);
    const hT = vsmin / fmax / o.ppw, ne = Math.max(8, Math.ceil((a - rb) / hT)), h = (a - rb) / ne, nn = ne + 1;
    const rs = Math.min(a, Math.max(rb, a - o.depth)), is = Math.round((rs - rb) / h), rsn = rb + is * h;
    // element coefficients: averages over the element (sub-samples every model node), so layers thinner than an element still count:
    // r⁴μ for the radial-derivative term by harmonic mean (layers in series), ρr⁴ and μr² by arithmetic mean (Backus-style)
    const P = new Float64Array(ne), M = new Float64Array(ne), Mu2 = new Float64Array(ne), ns = Math.max(2, Math.ceil(h / E.dr));
    for (let e = 0; e < ne; e++) { let hp = 0, mm = 0, mq = 0;
      for (let q = 0; q < ns; q++) { const rm = rb + (e + (q + 0.5) / ns) * h, rho = E1D.at(E, 'rho', rm), mu = rho * E1D.at(E, 'vs', rm) ** 2;
        hp += 1 / (rm ** 4 * mu); mm += rho * rm ** 4; mq += mu * rm * rm; }
      P[e] = ns / hp / h; M[e] = mm / ns * h; Mu2[e] = mq / ns * h; }
    const [wd, wo] = o.scheme === 'OPT3' ? [5 / 12, 1 / 12] : [1 / 3, 1 / 6];
    // receivers: dP_l^1/dθ table
    const nr = o.dists.length, kmax = Math.floor(fmax / df);
    const lmaxAll = Math.min(o.lcap || 900, Math.ceil(1.2 * 2 * Math.PI * fmax * a / vsmin) + 20);
    const dP = o.dists.map(d => { const th = d * Math.PI / 180, x = Math.cos(th), s = Math.sin(th), out = new Float64Array(lmaxAll + 1);
      let p0 = 0, p1 = -s;                                     // P_0^1 = 0, P_1^1 = −sinθ (Condon–Shortley)
      for (let l = 1; l <= lmaxAll; l++) { out[l] = -((l + 1) * p0 - l * x * p1) / s;
        const p2 = ((2 * l + 1) * x * p1 - (l + 1) * p0) / l; p0 = p1; p1 = p2; }
      return out; });
    const U = o.dists.map(() => ({ re: new Float64Array(kmax + 1), im: new Float64Array(kmax + 1) }));
    // complex tridiagonal solve (Thomas), A = ω²M̃ − K − Q̃
    const dr_ = new Float64Array(nn), di_ = new Float64Array(nn), lr = new Float64Array(nn), li = new Float64Array(nn), cr = new Float64Array(nn), ci = new Float64Array(nn);
    let work = 0;
    for (let kf = 1; kf <= kmax; kf++) {
      const wr = 2 * Math.PI * kf * df, w2r = wr * wr - wi * wi, w2i = -2 * wr * wi;     // ω = ωr − iωi
      const lmax = Math.min(lmaxAll, Math.ceil(1.2 * wr * a / vsmin) + 20);
      const stf = Math.exp(-(((kf * df) / (0.5 * fmax)) ** 2));
      for (let l = 1; l <= lmax; l++) {
        const q = l * (l + 1) - 2;
        // assemble diagonal (dr_+i di_) and off-diagonal (lr + i li) (symmetric)
        dr_.fill(0); di_.fill(0);
        for (let e = 0; e < ne; e++) {
          const md = w2r * M[e] * wd - P[e] - q * Mu2[e] * wd, mdi = w2i * M[e] * wd;
          const mo = w2r * M[e] * wo + P[e] - q * Mu2[e] * wo, moi = w2i * M[e] * wo;
          dr_[e] += md; di_[e] += mdi; dr_[e + 1] += md; di_[e + 1] += mdi; lr[e] = mo; li[e] = moi;
        }
        // right-hand side: only at the source node
        const f = rsn * (2 * l + 1) / (4 * Math.PI * l * (l + 1));
        // Thomas forward elimination; we need x at the top node only -> solve fully (n small)
        // c' and d' (complex)
        let pr = dr_[0], pi = di_[0];
        let den = pr * pr + pi * pi;
        cr[0] = (lr[0] * pr + li[0] * pi) / den; ci[0] = (li[0] * pr - lr[0] * pi) / den;
        let yr = is === 0 ? f : 0, yi = 0; let gr = (yr * pr + yi * pi) / den, gi = (yi * pr - yr * pi) / den;
        const Gr = new Float64Array(nn), Gi = new Float64Array(nn); Gr[0] = gr; Gi[0] = gi;
        for (let k = 1; k < nn; k++) {
          const ar = lr[k - 1], ai = li[k - 1];                       // sub-diagonal = super-diagonal
          pr = dr_[k] - (ar * cr[k - 1] - ai * ci[k - 1]); pi = di_[k] - (ar * ci[k - 1] + ai * cr[k - 1]);
          den = pr * pr + pi * pi;
          if (k < nn - 1) { cr[k] = (lr[k] * pr + li[k] * pi) / den; ci[k] = (li[k] * pr - lr[k] * pi) / den; }
          const br = (k === is ? f : 0) - (ar * Gr[k - 1] - ai * Gi[k - 1]), bi = -(ar * Gi[k - 1] + ai * Gr[k - 1]);
          Gr[k] = (br * pr + bi * pi) / den; Gi[k] = (bi * pr - br * pi) / den;
        }
        // top node value (back substitution not needed for the last unknown)
        const Wr = a * Gr[nn - 1] * stf, Wi = a * Gi[nn - 1] * stf;              // W = r w
        for (let j = 0; j < nr; j++) { const g = -dP[j][l]; U[j].re[kf] += Wr * g; U[j].im[kf] += Wi * g; }
        work += nn;
      }
    }
    const res = { U, df, wi, dt, Nt, h, ne, lmax: lmaxAll, kmax, rs: rsn, rb, work };
    res.traces = E1D.toTime(res, o.kind || 'disp');
    return res;
  };

  // spectra -> time series: displacement, velocity (× iω) or acceleration (× (iω)²), with ω = ωr − iωi
  // u(t) = Re Σ 2 U(ω) (iω)ⁿ e^{iωr t} · e^{ωi t} · e^{−ωi t}-correction  (the solver's complex frequency)
  E1D.toTime = function (res, kind) {
    const { U, df, wi, dt, Nt, kmax } = res, n = kind === 'acc' ? 2 : kind === 'vel' ? 1 : 0;
    return U.map(u => { const y = new Float64Array(Nt), fr = new Float64Array(kmax + 1), fi = new Float64Array(kmax + 1);
      for (let k = 1; k <= kmax; k++) {                                       // (iω)^n with iω = wi + i ωr
        let ar = 1, ai = 0; const wr = 2 * Math.PI * k * df;
        for (let m = 0; m < n; m++) { const t = ar * wi - ai * wr; ai = ar * wr + ai * wi; ar = t; }
        fr[k] = u.re[k] * ar - u.im[k] * ai; fi[k] = u.re[k] * ai + u.im[k] * ar; }
      for (let q = 0; q < Nt; q++) { const t = q * dt; let s = 0;
        for (let k = 1; k <= kmax; k++) { const ph = 2 * Math.PI * k * df * t; s += 2 * (fr[k] * Math.cos(ph) - fi[k] * Math.sin(ph)); }
        y[q] = s * Math.exp(wi * t) * df; }
      return y; });
  };

  // ------------------------------------------------------------------ travel times (constant-velocity shells, exact)
  // returns [{name, pts:[[deg, s], ...]}] for SH phases S, ScS, SS, SSS, sS, ScS2 and Love (4.4 km/s)
  E1D.travelTimes = function (E, depth, key = 'vs') {
    const a = E.R, rb = E1D.cmb(E), rs = a - depth, dr = E.dr;
    const shells = []; for (let k = 0; k < E.r.length - 1; k++) { const r1 = E.r[k], r2 = E.r[k + 1]; if (r1 < rb - 1e-6) continue; const v = 0.5 * (E[key][k] + E[key][k + 1]); if (v > 0.05) shells.push([r1, r2, v]); }
    // walk from radius rTop downward: to the turning point (mode 'turn') or to the CMB (mode 'cmb')
    const leg = (p, rTop, mode) => {   // p in km/s per radian → b = p v
      let th = 0, t = 0;
      for (let s = shells.length - 1; s >= 0; s--) {
        let [r1, r2, v] = shells[s]; if (r1 >= rTop) continue; if (r2 > rTop) r2 = rTop;
        const b = p * v;
        if (b >= r2) return mode === 'turn' ? { th, t } : null;                  // turned above this shell
        const lo = Math.max(r1, b), turn = b > r1;
        th += Math.acos(b / r2) - Math.acos(Math.min(1, b / lo)); t += (Math.sqrt(r2 * r2 - b * b) - Math.sqrt(Math.max(0, lo * lo - b * b))) / v;
        if (turn) return mode === 'turn' ? { th, t } : null;
      }
      return mode === 'cmb' ? { th, t } : null;
    };
    const up = (p, r0) => { let th = 0, t = 0; for (const [r1, r2, v] of shells) { if (r2 <= r0) continue; const lo = Math.max(r1, r0), b = p * v; if (b >= lo) return null;
        th += Math.acos(b / r2) - Math.acos(b / lo); t += (Math.sqrt(r2 * r2 - b * b) - Math.sqrt(lo * lo - b * b)) / v; } return { th, t }; };
    const vsrc = E1D.at(E, key, rs), pmax = rs / vsrc, out = [], N = 500, deg = 180 / Math.PI;
    const add = (name, f) => { const pts = []; for (let i = 0; i <= N; i++) { const p = pmax * (i / N) ** 0.7; const r = f(p); if (r) pts.push([r.th * deg, r.t]); } if (pts.length > 2) out.push({ name, pts }); };
    const comb = (...xs) => xs.some(x => !x) ? null : { th: xs.reduce((a, x) => a + x.th, 0), t: xs.reduce((a, x) => a + x.t, 0) };
    add('S', p => { const d = leg(p, rs, 'turn'), s = leg(p, a, 'turn'); return comb(d, s); });
    add('S', p => up(p * 0.999999, rs));                                               // direct upgoing S near the source
    add('sS', p => { const u = up(p, rs), s = leg(p, a, 'turn'); return comb(u, s, s); });
    add('SS', p => { const d = leg(p, rs, 'turn'), s = leg(p, a, 'turn'); return comb(d, s, s, s); });
    add('SSS', p => { const d = leg(p, rs, 'turn'), s = leg(p, a, 'turn'); return comb(d, s, s, s, s, s); });
    if (rb > 0) {
      add('ScS', p => { const d = leg(p, rs, 'cmb'), s = leg(p, a, 'cmb'); return comb(d, s); });
      add('ScS2', p => { const d = leg(p, rs, 'cmb'), s = leg(p, a, 'cmb'); return comb(d, s, s, s); });
    }
    out.push({ name: 'Love', pts: Array.from({ length: 91 }, (_, i) => [2 * i, 2 * i * Math.PI / 180 * a / 4.4]) });   // ≈ 4.4 km/s group speed
    // fold distances beyond 180°
    for (const c of out) c.pts = c.pts.map(([d, t]) => [d > 180 ? 360 - d : d, t]);
    return out;
  };

  // ------------------------------------------------------------------ neutrinos (3 flavours, δ = 0, normal ordering)
  // H = U diag(0, Δm²21, Δm²31) Uᵀ / 2E + diag(V, 0, 0),  V = 7.63e-14 eV × Ye × ρ[g/cm³]   (approximate parameters)
  const NU = { th12: 33.4, th13: 8.57, th23: 49.0, dm21: 7.42e-5, dm31: 2.51e-3 };
  const rad = Math.PI / 180;
  const PMNS = (() => { const s12 = Math.sin(NU.th12 * rad), c12 = Math.cos(NU.th12 * rad), s13 = Math.sin(NU.th13 * rad), c13 = Math.cos(NU.th13 * rad), s23 = Math.sin(NU.th23 * rad), c23 = Math.cos(NU.th23 * rad);
    return [[c12 * c13, s12 * c13, s13], [-s12 * c23 - c12 * s23 * s13, c12 * c23 - s12 * s23 * s13, s23 * c13], [s12 * s23 - c12 * c23 * s13, -c12 * s23 - s12 * c23 * s13, c23 * c13]]; })();
  const KPH = 5.0677e9;                                         // phase per (eV · km): 1 / (ħc) = 1/1.97327e-10 eV·km
  function jacobi3(A) {                                         // real symmetric 3×3 → [values, vectors (columns)]
    const a = A.map(r => r.slice()), V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    for (let sw = 0; sw < 30; sw++) {
      let off = Math.abs(a[0][1]) + Math.abs(a[0][2]) + Math.abs(a[1][2]); if (off < 1e-30) break;
      for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
        if (Math.abs(a[p][q]) < 1e-300) continue;
        const th = 0.5 * Math.atan2(2 * a[p][q], a[q][q] - a[p][p]), c = Math.cos(th), s = Math.sin(th);
        for (let k = 0; k < 3; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
        for (let k = 0; k < 3; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
        for (let k = 0; k < 3; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
      }
    }
    return [[a[0][0], a[1][1], a[2][2]], V];
  }
  const Hvac = E => { const d = [0, NU.dm21, NU.dm31].map(x => x / (2 * E * 1e9)), H = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++) H[i][j] += PMNS[i][k] * d[k] * PMNS[j][k]; return H; };
  E1D.hvac = Hvac;
  // complex 3×3 matrices as [re[9], im[9]]
  const cmul = (A, B) => { const r = new Float64Array(9), m = new Float64Array(9);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { let sr = 0, si = 0; for (let k = 0; k < 3; k++) { const ar = A[0][3 * i + k], ai = A[1][3 * i + k], br = B[0][3 * k + j], bi = B[1][3 * k + j]; sr += ar * br - ai * bi; si += ar * bi + ai * br; } r[3 * i + j] = sr; m[3 * i + j] = si; }
    return [r, m]; };
  // probabilities P[α][β] (from α to β) for one path through E at zenith cosz (< 0 = up through the Earth)
  E1D.nuProb = function (Ea, Egev, cosz, Hv) {
    const R = Ea.R, rcore = E1D.cmb(Ea), L = cosz < 0 ? -2 * R * cosz : 0;
    if (L <= 0) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    const n = Math.max(4, Math.ceil(L / 80)), dx = L / n;
    let S = [Float64Array.from([1, 0, 0, 0, 1, 0, 0, 0, 1]), new Float64Array(9)];
    for (let s = 0; s < n; s++) {
      const x = (s + 0.5) * dx, r = Math.sqrt(Math.max(0, R * R + x * x + 2 * R * x * cosz));
      const rho = E1D.at(Ea, 'rho', r), Ye = r < rcore ? 0.4656 : 0.4957, V = 7.63e-14 * Ye * rho;
      const H = Hv.map(row => row.slice()); H[0][0] += V;
      const [lam, Vec] = jacobi3(H), ph = lam.map(l => -l * dx * KPH);
      const st = [new Float64Array(9), new Float64Array(9)];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { let sr = 0, si = 0; for (let k = 0; k < 3; k++) { const w = Vec[i][k] * Vec[j][k]; sr += w * Math.cos(ph[k]); si += w * Math.sin(ph[k]); } st[0][3 * i + j] = sr; st[1][3 * i + j] = si; }
      S = cmul(st, S);
    }
    const P = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let al = 0; al < 3; al++) for (let be = 0; be < 3; be++) P[al][be] = S[0][3 * be + al] ** 2 + S[1][3 * be + al] ** 2;
    return P;
  };
  // perfect detector: counts of e, μ, τ per cos(zenith) bin, atmospheric-like flux Φμ = 2Φe ∝ E^−2.7, σ ∝ E
  E1D.nuCounts = function (Ea, o) {
    const nb = o.nbins || 20, ne = o.ne || 40, E0 = o.Emin || 1, E1 = o.Emax || 100, total = o.total || 10000;
    const Es = Array.from({ length: ne }, (_, i) => E0 * (E1 / E0) ** ((i + 0.5) / ne)), dlog = Math.log(E1 / E0) / ne;
    const Hs = Es.map(Hvac), counts = [[], [], []], ref = [[], [], []];
    let norm = 0;
    for (let b = 0; b < nb; b++) {
      const cz = -1 + (b + 0.5) * 2 / nb, c = [0, 0, 0], c0 = [0, 0, 0];
      Es.forEach((E, i) => { const w = E ** -2.7 * E * E * dlog;               // Φ(E) σ(E) dE with dE = E dlnE
        const P = E1D.nuProb(Ea, E, cz, Hs[i]), fl = [w, 2 * w, 0];
        for (let be = 0; be < 3; be++) { c[be] += fl[0] * P[0][be] + fl[1] * P[1][be]; c0[be] += fl[be]; } });
      for (let be = 0; be < 3; be++) { counts[be].push(c[be]); ref[be].push(c0[be]); } norm += c0[0] + c0[1];
    }
    const f = total / norm; for (const A of [counts, ref]) for (const row of A) for (let i = 0; i < row.length; i++) row[i] *= f;
    return { counts, ref, nb };
  };
}
