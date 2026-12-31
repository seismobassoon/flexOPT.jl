// ---- 1-D Earth: editable profile, movable CMB and ICB, SH and P-SV seismograms (DSM-style, CONV3/OPT3), travel times, neutrinos ----
const E1D = {};
{
  // ------------------------------------------------------------------ profile
  // E = { name, R, dr, cmb, icb, r[], vp[], vs[], rho[] } on nodes r_k = k·dr (km, km/s, g/cm³);
  // cmb, icb = exact radii of the liquid layer (icb = 0: no inner core); nodes with icb <= r <= cmb are liquid
  const poly = (c, x) => c[0] + c[1] * x + c[2] * x * x + c[3] * x * x * x;
  E1D.fromZones = function (Z, name, dr = 5) {
    const liq = Z.filter(z => z[1] > z[0] && !z[3].some(c => c !== 0)), cmb = liq.length ? Math.max(...liq.map(z => z[1])) : 0, icb = liq.length ? Math.min(...liq.map(z => z[0])) : 0;
    const R = Z[Z.length - 1][1], n = Math.round(R / dr) + 1, r = new Float64Array(n), vp = new Float64Array(n), vs = new Float64Array(n), rho = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      const rr = Math.min(R, k * dr), q = Math.min(rr, 0.995 * R);          // outer 0.5 %: layer below (no 1-km regolith)
      const z = Z.find(z => z[1] > z[0] && q >= z[0] && q <= z[1]) || Z[Z.length - 1];
      r[k] = rr; vp[k] = poly(z[2], rr / R); vs[k] = Math.max(0, poly(z[3], rr / R)); rho[k] = z[4] ? poly(z[4], rr / R) : 1.74 * vp[k] ** 0.25;
    }
    return { name, R, dr, cmb, icb, r, vp, vs, rho };
  };
  E1D.clone = E => ({ name: E.name, R: E.R, dr: E.dr, cmb: E.cmb, icb: E.icb, r: E.r.slice(), vp: E.vp.slice(), vs: E.vs.slice(), rho: E.rho.slice() });
  E1D.cmb = E => E.cmb;                                                       // core-mantle boundary, 0 if no liquid core
  // regions from the centre up: { solid, r0, r1 (exact), k0, k1 (first and last node inside) }
  E1D.regions = function (E) {
    const n = E.r.length - 1, k = r => Math.floor(r / E.dr + 1e-9), out = [];
    if (!(E.cmb > 0)) return [{ solid: true, r0: 0, r1: E.R, k0: 0, k1: n }];
    const ki = E.icb > 0 ? Math.ceil(E.icb / E.dr - 1e-9) : 0, kc = k(E.cmb);
    if (E.icb > 0) out.push({ solid: true, r0: 0, r1: E.icb, k0: 0, k1: ki - 1 });
    out.push({ solid: false, r0: E.icb, r1: E.cmb, k0: ki, k1: kc }, { solid: true, r0: E.cmb, r1: E.R, k0: kc + 1, k1: n });
    return out;
  };
  // value at rr from the nodes of region g only (never mixes the two sides of the CMB or ICB)
  E1D.in = function (E, key, rr, g) {
    const x = Math.min(g.k1, Math.max(g.k0, rr / E.dr)), i = Math.min(g.k1, Math.floor(x)), j = Math.min(g.k1, i + 1), w = x - i, a = E[key];
    return (1 - w) * a[i] + w * a[j];
  };
  // move the CMB and ICB of model B (new model returned): each region keeps its own values; where it grows, its boundary value is
  // extended. A planet without inner core gets one with the PREM contrasts at the ICB (Vp +6 %, ρ +5 %, Vs = Vp / 3.15).
  E1D.LIM = E => { const f = x => Math.floor(x / 10) * 10; return { cmb: [200, f(E.R - 800)], icb: [50, 100] }; };   // icb: smallest radius, thinnest liquid layer
  E1D.setCores = function (B, cmb, icb) {
    const L = E1D.LIM(B), E = E1D.clone(B), old = E1D.regions(B), pick = (solid, up) => old.find(g => g.solid === solid && (!solid || (g.r1 === B.R) === up));
    E.cmb = Math.max(L.cmb[0], Math.min(L.cmb[1], cmb)); E.icb = Math.min(icb, E.cmb - L.icb[1]); if (E.icb < L.icb[0]) E.icb = 0;
    for (const g of E1D.regions(E)) { const up = g.r1 === E.R; let o = pick(g.solid, up), fz = !o; if (fz) o = pick(false);
      for (let k = g.k0; k <= g.k1; k++) { const q = Math.min(o.k1, Math.max(o.k0, k));
        E.vp[k] = B.vp[q] * (fz ? 1.064 : 1); E.rho[k] = B.rho[q] * (fz ? 1.05 : 1); E.vs[k] = fz ? E.vp[k] / 3.15 : B.vs[q]; } }
    return E;
  };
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
    const rb = E1D.cmb(E) || 0.02 * E.R, a = E.R, man = E1D.regions(E).pop();
    let vsmin = Infinity; for (let k = 0; k < E.r.length; k++) if (E.r[k] >= rb && E.vs[k] > 0) vsmin = Math.min(vsmin, E.vs[k]);
    const hT = vsmin / fmax / o.ppw, ne = Math.max(8, Math.ceil((a - rb) / hT)), h = (a - rb) / ne, nn = ne + 1;
    const rs = Math.min(a, Math.max(rb, a - o.depth)), is = Math.round((rs - rb) / h), rsn = rb + is * h;
    // element coefficients: averages over the element (sub-samples every model node), so layers thinner than an element still count:
    // r⁴μ for the radial-derivative term by harmonic mean (layers in series), ρr⁴ and μr² by arithmetic mean (Backus-style)
    const P = new Float64Array(ne), M = new Float64Array(ne), Mu2 = new Float64Array(ne), ns = Math.max(2, Math.ceil(h / E.dr));
    for (let e = 0; e < ne; e++) { let hp = 0, mm = 0, mq = 0;
      for (let q = 0; q < ns; q++) { const rm = rb + (e + (q + 0.5) / ns) * h, rho = E1D.in(E, 'rho', rm, man), mu = rho * E1D.in(E, 'vs', rm, man) ** 2;
        hp += 1 / (rm ** 4 * mu); mm += rho * rm ** 4; mq += mu * rm * rm; }
      P[e] = ns / hp / h; M[e] = mm / ns * h; Mu2[e] = mq / ns * h; }
    const [wd, wo] = o.scheme === 'OPT3' ? [5 / 12, 1 / 12] : [1 / 3, 1 / 6];
    // receivers: dP_l^1/dθ table
    const nr = o.dists.length, kmax = Math.floor(fmax / df);
    const lmaxAll = Math.min(o.lcap || 900, Math.ceil(1.2 * 2 * Math.PI * fmax * a / vsmin) + 60);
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
      const lmax = Math.min(lmaxAll, Math.ceil(1.2 * wr * a / vsmin) + 60);
      const stf0 = Math.exp(-(((kf * df) / (0.5 * fmax)) ** 2));
      for (let l = 1; l <= lmax; l++) {
        const q = l * (l + 1) - 2, tp = (lmax - l) / 42, stf = tp < 1 ? stf0 * 0.5 * (1 - Math.cos(Math.PI * tp)) : stf0;   // last degrees faded out: a sharp cut rings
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

  // ------------------------------------------------------------------ P-SV seismograms (whole planet: solid / liquid core / solid)
  // u = U Y r̂ + V ∇₁Y / k, k² = l(l+1). Solid: strain energy of U, V; liquid: Q with p = ωQ; symmetric coupling ± ω r² U Q at
  // the ICB and CMB. No gravity, no attenuation (as for SH). Every region has its own grid; the interfaces and the source are nodes.
  // test functions = hats. CONV3: trial functions = hats too. OPT3: trial functions = Taylor expansions, i.e. in each element the straight
  // line − ½ u″ (x − x₀)(x₁ − x), u″ from second differences (one-sided at the ends of a region); for the zeroth-order terms this is
  // (1/12, 5/6, 1/12) as for SH, and the first-derivative U–V coupling (absent from SH) and the boundary rows get the same accuracy
  // sources at the pole: 'side' = horizontal force along x̂ (receivers at azimuth 0), 'down' = vertical force, 'explosion' = isotropic moment
  E1D.psv = function (E, o) {
    const fmax = 1 / o.tmin, Tw = o.Tw, Nt = o.Nt || 1024, dt = Tw / Nt, df = 1 / Tw, wi = Math.log(50) / Tw, a = E.R, kmax = Math.floor(fmax / df);
    const RG = E1D.regions(E), top = RG[RG.length - 1], m1 = (o.src || 'down') === 'side', expl = o.src === 'explosion';
    const rs = Math.min(a, Math.max(top.r0 + 20, a - o.depth));
    const blocks = []; for (const g of RG) { if (g === top && rs < a - 1e-6) blocks.push([g, g.r0, rs], [g, rs, g.r1]); else blocks.push([g, g.r0, g.r1]); }
    // elements, bottom to top
    const el = []; let vsmin = Infinity;
    for (const [g, r0, r1] of blocks) {
      let v = Infinity; for (let k = g.k0; k <= g.k1; k++) { const x = E[g.solid ? 'vs' : 'vp'][k]; v = Math.min(v, x); if (g === top) vsmin = Math.min(vsmin, x); }
      const n = Math.max(1, Math.ceil((r1 - r0) / (v / fmax / o.ppw) - 1e-9)), h = (r1 - r0) / n;
      for (let e = 0; e < n; e++) el.push({ g, r0: r0 + e * h, h, lo: e === 0, hi: e === n - 1 });
    }
    const ne = el.length, opt = o.scheme === 'OPT3', wd = 1 / 3, wo = 1 / 6;
    // unknowns: (U, V) per solid node, Q per liquid node; both kinds at an interface. D0[e] = first unknown of the lower node of e
    const D0 = new Int32Array(ne), solid = new Uint8Array(ne), slow = new Float64Array(ne), O3 = new Array(ne).fill(null), C = new Float64Array(18 * ne), coup = [];
    let nd = 0;
    for (let e = 0; e < ne; e++) {
      const { g, r0, h } = el[e], w = g.solid ? 2 : 1; solid[e] = g.solid ? 1 : 0;
      if (e === 0) nd = 0; else { nd += solid[e - 1] ? 2 : 1;                       // now at the upper node of e−1
        if (g !== el[e - 1].g) { const up = nd; nd += solid[e - 1] ? 2 : 1; coup.push(solid[e - 1] ? [up, nd, -r0 * r0] : [up, nd, r0 * r0]); } }
      D0[e] = nd;
      const ns = Math.max(2, Math.ceil(h / E.dr)); let v = 0, ic = 0, il = 0, x = 0, y = 0, N = 0, ro = 0, iro = 0, ik = 0;
      for (let q = 0; q < ns; q++) { const r = r0 + (q + 0.5) / ns * h, rho = E1D.in(E, 'rho', r, g), vp = E1D.in(E, 'vp', r, g), vs = g.solid ? E1D.in(E, 'vs', r, g) : 0;
        const M = rho * vp * vp, mu = rho * vs * vs, la = M - 2 * mu; v += 1 / (g.solid ? vs : vp);
        ro += rho / ns; iro += 1 / rho / ns; ik += 1 / M / ns; ic += 1 / M / ns; x += la / M / ns; y += 4 * mu * (M - mu) / M / ns; if (g.solid) { il += 1 / mu / ns; N += mu / ns; } }
      slow[e] = v / ns;
      // ∫r², ∫r φ1, ∫r φ2 over the element; zeroth-order weights
      const r1 = r0 + h, R2 = (r1 ** 3 - r0 ** 3) / 3, p1 = h * (r0 / 3 + r1 / 6), p2 = h * (r0 / 6 + r1 / 3), Z = [h * wd, h * wo], c = 18 * e;
      if (g.solid) {                                                                // thin layers: Backus averages C, F, A, L, N
        const Cc = 1 / ic, F = x * Cc, Am = y + x * x * Cc - N, L = 1 / il, p = [p1, p2], s = [-1, 1], J = (i, j) => s[i] * p[j] / h, zz = (i, j) => Z[i === j ? 0 : 1];
        [[0, 0], [0, 1], [1, 1]].forEach(([i, j], q) => {
          const ss = R2 * s[i] * s[j] / h / h, z = zz(i, j), JJ = (i === j ? (i ? r1 : -r0) : 0) - z;      // ∫ r (φiφj)′ by parts
          C[c + q] = Cc * ss + 2 * F * JJ + 4 * Am * z; C[c + 3 + q] = L * z;       // UU: constant, × k²
          C[c + 6 + q] = L * (ss - JJ + z) - 2 * N * z; C[c + 9 + q] = (Am + N) * z; });   // VV
        [[0, 0], [0, 1], [1, 0], [1, 1]].forEach(([i, j], q) => { C[c + 12 + q] = -F * J(i, j) - 2 * Am * zz(i, j) + L * (J(j, i) - zz(i, j)); });   // U_i V_j, × k
        C[c + 16] = ro * R2 * wd; C[c + 17] = ro * R2 * wo;
        O3[e] = [h * (4 * Am - 2 * F), h * L, h * (2 * L - 2 * N), h * (Am + N), -h * (2 * Am + L), ro * R2, -(F + L) * (r0 + r1) / 2];
      } else {
        [[0, 0], [0, 1], [1, 1]].forEach(([i, j], q) => { C[c + q] = R2 * (i === j ? 1 : -1) / h / h / ro; C[c + 3 + q] = iro * Z[i === j ? 0 : 1]; });
        C[c + 16] = ik * R2 * wd; C[c + 17] = ik * R2 * wo; O3[e] = [0, h * iro, 0, 0, 0, ik * R2, 0];
      }
    }
    // OPT3: second differences at the lower and upper node of e, on the nodes e−1 … e+2
    const SD = el.map(({ lo, hi }) => !opt || (lo && hi) ? null : [lo ? [0, 1, -2, 1] : [1, -2, 1, 0], hi ? [1, -2, 1, 0] : [0, 1, -2, 1], lo]);
    nd += 4; const n = nd;                                                          // the last element is solid
    let es = ne; for (let e = 0; e < ne; e++) if (Math.abs(el[e].r0 - rs) < 1e-6 && el[e].g === top) { es = e; break; }     // source = lower node of es (ne: surface)
    const ds = es < ne ? D0[es] : n - 2;
    // degrees beyond the travelling waves (near field of a shallow source): lx more, faded out smoothly (a sharp cut rings at every distance)
    const lx = Math.max(60, Math.min(o.lx || 300, Math.ceil(7 * a / Math.max(1, a - rs))));
    // P_l^m(cosθ) and its θ-derivative
    const nr = o.dists.length, lmaxAll = Math.min(o.lcap || 900, Math.ceil(1.2 * 2 * Math.PI * fmax * a / vsmin) + lx);
    const PL = o.dists.map(d => { const th = d * Math.PI / 180, x = Math.cos(th), s = Math.sin(th), P = new Float64Array(lmaxAll + 1), dP = new Float64Array(lmaxAll + 1);
      let q0 = 1, q1 = x, p0 = 0, p1 = -s; if (!m1) P[0] = 1;
      for (let l = 1; l <= lmaxAll; l++) {
        if (m1) { P[l] = p1; dP[l] = -((l + 1) * p0 - l * x * p1) / s; } else { P[l] = q1; dP[l] = p1; }
        const p2 = ((2 * l + 1) * x * p1 - (l + 1) * p0) / l, q2 = ((2 * l + 1) * x * q1 - l * q0) / (l + 1); p0 = p1; p1 = p2; q0 = q1; q1 = q2; }
      return [P, dP]; });
    const mk = () => o.dists.map(() => ({ re: new Float64Array(kmax + 1), im: new Float64Array(kmax + 1) })), UZ = mk(), UR = mk();
    // band matrix (half-width 3, or 5 for OPT3): A[2B i + j + B] = a(i, j); elimination from the bottom, only the surface values are needed
    const B = opt ? 5 : 3, bw = 2 * B + 1, B2 = 2 * B, Ar = new Float64Array(bw * (n + 6)), Ai = new Float64Array(bw * (n + 6)), br = new Float64Array(n + 4), bi = new Float64Array(n + 4);
    let work = 0;
    for (let kf = 1; kf <= kmax; kf++) {
      const wr = 2 * Math.PI * kf * df, w2r = wr * wr - wi * wi, w2i = -2 * wr * wi;               // ω = ωr − iωi
      const lmax = Math.min(lmaxAll, Math.ceil(1.2 * wr * a / vsmin) + lx), stf0 = Math.exp(-(((kf * df) / (0.5 * fmax)) ** 2));
      for (let l = m1 ? 1 : 0; l <= lmax; l++) {
        const k2 = l * (l + 1), k = Math.sqrt(k2), tp = (lmax - l) / (0.7 * lx), stf = tp < 1 ? stf0 * 0.5 * (1 - Math.cos(Math.PI * tp)) : stf0;
        // start where the field, evanescent from there up to the source, is negligible (e⁻¹²)
        let e0 = Math.min(ne - 1, es - 1), ex = 0;
        for (; e0 > 0; e0--) { const rm = el[e0].r0 + 0.5 * el[e0].h, q = k2 / (rm * rm) - (wr * slow[e0]) ** 2; if (q > 0) ex += Math.sqrt(q) * el[e0].h; if (ex > 12) break; }
        const d0 = D0[e0]; Ar.fill(0, bw * d0); Ai.fill(0, bw * d0); br.fill(0, d0); bi.fill(0, d0);
        for (let e = e0; e < ne; e++) {
          const c = 18 * e, i = D0[e], md = C[c + 16], mo = C[c + 17], mdr = w2r * md, mdi = w2i * md, mor = w2r * mo, moi = w2i * mo;
          const p = bw * i + B, q = p + bw;                                          // diagonals of the unknowns i, i+1 (then i+2, i+3)
          if (solid[e]) {
            const s = q + bw, t = s + bw; let x;
            Ar[p] += mdr - C[c] - k2 * C[c + 3]; Ai[p] += mdi; x = mor - C[c + 1] - k2 * C[c + 4]; Ar[p + 2] += x; Ai[p + 2] += moi; Ar[s - 2] += x; Ai[s - 2] += moi; Ar[s] += mdr - C[c + 2] - k2 * C[c + 5]; Ai[s] += mdi;
            Ar[q] += mdr - C[c + 6] - k2 * C[c + 9]; Ai[q] += mdi; x = mor - C[c + 7] - k2 * C[c + 10]; Ar[q + 2] += x; Ai[q + 2] += moi; Ar[t - 2] += x; Ai[t - 2] += moi; Ar[t] += mdr - C[c + 8] - k2 * C[c + 11]; Ai[t] += mdi;
            x = k * C[c + 12]; Ar[p + 1] -= x; Ar[q - 1] -= x; x = k * C[c + 13]; Ar[p + 3] -= x; Ar[t - 3] -= x; x = k * C[c + 14]; Ar[q + 1] -= x; Ar[s - 1] -= x; x = k * C[c + 15]; Ar[s + 1] -= x; Ar[t - 1] -= x;
          } else {
            const x = mor - C[c + 1] - k2 * C[c + 4];
            Ar[p] += mdr - C[c] - k2 * C[c + 3]; Ai[p] += mdi; Ar[p + 1] += x; Ai[p + 1] += moi; Ar[q - 1] += x; Ai[q - 1] += moi; Ar[q] += mdr - C[c + 2] - k2 * C[c + 5]; Ai[q] += mdi;
          }
          const X = SD[e]; if (X && (e > e0 || X[2])) {                               // the −½ u″ (x − x₀)(x₁ − x) part of the trial functions
            const Y = O3[e], w = solid[e] ? 2 : 1, uu = (Y[0] + k2 * Y[1] - w2r * Y[5]) / 24, vv = (Y[2] + k2 * Y[3] - w2r * Y[5]) / 24, uv = k * Y[4] / 24, mi = -w2i * Y[5] / 24, cc = k * Y[6] / 24;
            for (let j = 0; j < 2; j++) { const U = i + w * j, sg = j ? cc : -cc;       // row U (or Q) of node j, then row V
              for (let m = 0; m < 4; m++) { const g = X[j][m], y = X[0][m] + X[1][m], col = i + w * (m - 1); if (g === 0 && y === 0) continue;
                const z = B2 * U + col + B; Ar[z] += uu * g; Ai[z] += mi * g;
                if (w === 2) { Ar[z + 1] += uv * g + sg * y; Ar[z + B2] += uv * g - sg * y; Ar[z + bw] += vv * g; Ai[z + bw] += mi * g; } } }
          }
        }
        for (const [i, j, r2] of coup) if (i >= d0) for (const z of [B2 * i + j + B, B2 * j + i + B]) { Ar[z] += wr * r2; Ai[z] -= wi * r2; }
        // source (b = −load), per unit norm 4π/(2l+1) [m = 0] or 2π l(l+1)/(2l+1) [m = 1]
        const f = (2 * l + 1) / (4 * Math.PI);
        if (m1) br[ds + 1] = f / k;
        else if (!expl) br[ds] = f;
        else {                                                                       // −(U′ + (2U − kV)/r), mean of the two elements around the node
          const hb = el[es - 1].h, two = es < ne, wb = two ? 0.5 / hb : 1 / hb, wa = two ? 0.5 / el[es].h : 0;
          br[ds] = -f * (wb - wa + 2 / rs); br[ds + 1] = f * k / rs; if (ds - 2 >= d0) br[ds - 2] = f * wb; if (two) br[ds + 2] = -f * wa;
        }
        for (let i = d0; i < n - 1; i++) {
          const p = bw * i + B, dr = Ar[p], di = Ai[p], den = 1 / (dr * dr + di * di), jm = Math.min(B, n - 1 - i);
          for (let j = 1; j <= jm; j++) {
            const t = p + B2 * j, xr = Ar[t], xi = Ai[t]; if (xr === 0 && xi === 0) continue;       // t: a(i + j, i)
            const mr = (xr * dr + xi * di) * den, mi = (xi * dr - xr * di) * den;
            for (let q = 1; q <= jm; q++) { const yr = Ar[p + q], yi = Ai[p + q]; Ar[t + q] -= mr * yr - mi * yi; Ai[t + q] -= mr * yi + mi * yr; }
            br[i + j] -= mr * br[i] - mi * bi[i]; bi[i + j] -= mr * bi[i] + mi * br[i];
          }
        }
        // surface values: V (last unknown), then U
        let p = bw * (n - 1) + B, den = Ar[p] ** 2 + Ai[p] ** 2; const Vr = (br[n - 1] * Ar[p] + bi[n - 1] * Ai[p]) / den, Vi = (bi[n - 1] * Ar[p] - br[n - 1] * Ai[p]) / den;
        p -= bw; den = Ar[p] ** 2 + Ai[p] ** 2; const xr = br[n - 2] - (Ar[p + 1] * Vr - Ai[p + 1] * Vi), xi = bi[n - 2] - (Ar[p + 1] * Vi + Ai[p + 1] * Vr);
        const Ur = (xr * Ar[p] + xi * Ai[p]) / den * stf, Ui = (xi * Ar[p] - xr * Ai[p]) / den * stf, sk = l ? stf / k : 0;
        for (let j = 0; j < nr; j++) { const P = PL[j][0][l], dP = PL[j][1][l] * sk; UZ[j].re[kf] += Ur * P; UZ[j].im[kf] += Ui * P; UR[j].re[kf] += Vr * dP; UR[j].im[kf] += Vi * dP; }
        work += n - d0;
      }
    }
    const res = { UZ, UR, U: null, df, wi, dt, Nt, ne, lmax: lmaxAll, kmax, rs, rb: top.r0, work };
    E1D.pick(res, o.comp || 'Z', o.kind || 'disp');
    return res;
  };
  // Z or R of a P-SV result: both are computed together, so this needs no new computation
  E1D.pick = function (res, comp, kind) { res.U = comp === 'R' ? res.UR : res.UZ; res.traces = E1D.toTime(res, kind); };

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
  // returns [{name, pts:[[deg, s], ...]}]: SH = S, ScS, SS, SSS, sS, ScS2, Love; P-SV = P, pP, PP, PcP, PKP, PKiKP, PKIKP (+ S, SS, ScS, SKS), Rayleigh
  E1D.travelTimes = function (E, depth, comp = 'SH', src = 'down') {
    const a = E.R, RG = E1D.regions(E), man = RG[RG.length - 1], oc = RG.length > 1 ? RG[RG.length - 2] : null, ic = RG.length > 2 ? RG[0] : null, rb = man.r0, rs = Math.max(rb + (rb > 0 ? 20 : 0), a - depth);
    const shells = (g, key) => { const b = [g.r0]; for (let k = g.k0; k <= g.k1; k++) if (E.r[k] > g.r0 + 1e-6 && E.r[k] < g.r1 - 1e-6) b.push(E.r[k]); b.push(g.r1);
      return b.slice(1).map((r2, i) => [b[i], r2, E1D.in(E, key, 0.5 * (b[i] + r2), g)]); };
    // walk from radius rTop down to the turning point (turn = true) or to the bottom of the region (turn = false)
    const down = sh => (p, rTop) => { let th = 0, t = 0;                                    // p in km / (km/s) per radian → b = p v
      for (let s = sh.length - 1; s >= 0; s--) {
        let [r1, r2, v] = sh[s]; if (r1 >= rTop) continue; if (r2 > rTop) r2 = rTop;
        const b = p * v; if (b >= r2) return { th, t, turn: true };
        const turn = b > r1, lo = turn ? b : r1;
        th += Math.acos(b / r2) - (lo > 0 ? Math.acos(Math.min(1, b / lo)) : Math.PI / 2); t += (Math.sqrt(r2 * r2 - b * b) - Math.sqrt(Math.max(0, lo * lo - b * b))) / v;
        if (turn) return { th, t, turn: true };
      }
      return { th, t, turn: false }; };
    const out = [], N = 500, deg = 180 / Math.PI;
    // fine = dense near grazing incidence
    const add = (name, pmax, f, fine = false) => { let pts = []; const flush = () => { if (pts.length > 2) out.push({ name, pts }); pts = []; };
      for (let i = 0; i <= N; i++) { const r = f(pmax * (fine ? Math.sin(Math.PI / 2 * i / N) : (i / N) ** 0.7)); if (r) pts.push([r[0] * deg, r[1]]); else flush(); } flush(); };
    const sum = (...xs) => xs.reduce(([h, t], [n, x]) => [h + n * x.th, t + n * x.t], [0, 0]);  // Σ n × leg
    // phases that stay one wave type in the mantle; names follow the letter w
    const body = (w, key, list) => {
      const dn = down(shells(man, key)), pm = rs / E1D.in(E, key, rs, man), D = p => dn(p, a), S = p => dn(p, rs), on = q => list.includes(q);
      const turn = (nD, nS) => p => { const d = D(p), s = S(p); return d.turn && s.turn ? sum([nD, d], [nS, s]) : null; };
      const core = (nD, nS) => p => { const d = D(p), s = S(p); return !d.turn && !s.turn ? sum([nD, d], [nS, s]) : null; };
      add(w, pm, turn(1, 1));
      if (depth > 0) { add(w, pm * 0.999999, turn(1, -1));                                                  // direct upgoing wave near the source
        if (on('s')) add(w.toLowerCase() + w, pm, turn(3, -1)); }
      add(w + w, pm, turn(3, 1)); if (on('3')) add(w + w + w, pm, turn(5, 1));
      if (rb > 0) { add(w + 'c' + w, pm, core(1, 1)); if (on('c2')) add(w + 'c' + w + '2', pm, core(3, 1)); }
      if (oc && on('K')) {
        const ko = down(shells(oc, 'vp')), ki = ic && down(shells(ic, 'vp')), pk = rb / E1D.in(E, 'vp', rb, oc);
        const K = g => p => { const d = D(p), s = S(p); if (d.turn || s.turn) return null; const k = ko(p, rb), x = g(p, k); return x && sum([1, d], [1, s], ...x); };
        add(w + 'K' + w, pk, K((p, k) => (k.turn || !ic) ? [[2, k]] : null));
        if (ic && w === 'P') { const v = r => E1D.in(E, 'vp', r, r < ic.r1 ? ic : oc), pi = ic.r1 / v(ic.r1);
          add('PKiKP', Math.min(pk, pi) * 0.999999, K((p, k) => k.turn ? null : [[2, k]]), true);
          add('PKIKP', Math.min(pk, pi, ic.r1 / v(ic.r1 - 1e-6)) * 0.999999, K((p, k) => { if (k.turn) return null; const i = ki(p, oc.r0); return i.turn && i.th > 0 ? [[2, k], [2, i]] : null; }), true); }
      }
    };
    const surf = (name, v) => out.push({ name, pts: Array.from({ length: 91 }, (_, i) => [2 * i, 2 * i * Math.PI / 180 * a / v]) });
    if (comp === 'SH') { body('S', 'vs', ['s', '3', 'c2']); surf('Love', 4.4); }                              // ≈ 4.4 km/s group speed
    else {
      body('P', 'vp', ['s', 'K']); if (src !== 'explosion') body('S', 'vs', ['K']);
      let v = 0; for (let q = 0; q < 30; q++) v += E1D.in(E, 'vs', a - (q + 0.5) / 30 * 150, man) / 30;           // mean Vs of the top 150 km
      surf('Rayleigh', 0.88 * v);
    }
    for (const c of out) c.pts = c.pts.map(([d, t]) => { d %= 360; return [d > 180 ? 360 - d : d, t]; });       // fold distances beyond 180°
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
      const rho = E1D.at(Ea, 'rho', r), Ye = r <= rcore ? 0.4656 : 0.4957, V = 7.63e-14 * Ye * rho;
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
