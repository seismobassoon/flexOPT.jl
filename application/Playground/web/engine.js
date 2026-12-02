// ---- engine: same schemes as application/Playground/core.jl ----
//  wave, diffusion : true OPT (Geller–Takeuchi predictor–corrector, 3×3 stencil) vs CONV
//  custom          : typed linear equation, RK4 in time; CONV = 2nd-order centred, OPT-style = 4th order
//  elastic         : P-SV velocity–stress staggered grid; CONV = 2nd order, OPT-style = 4th order
const PAD = 30, MAXS = 40000;
const ricker = (t, f0, t0) => { const a = (Math.PI * f0 * (t - t0)) ** 2; return (1 - 2 * a) * Math.exp(-a); };
const EDGEFLAGS = { open: [1, 1, 1, 1], walls: [0, 0, 0, 0], freetop: [1, 1, 0, 1] }; // left right top bottom
const SCH = ['OPT', 'CONV'];

function sampleArr(m, arr, N) {
  const h = m.W / N, nx = N, nz = Math.max(10, Math.round(m.D / h)), v = new Float64Array(nx * nz);
  for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) {
    const i0 = Math.min(m.nx - 1, Math.floor((i + 0.5) * m.nx / nx)), j0 = Math.min(m.nz - 1, Math.floor((j + 0.5) * m.nz / nz));
    v[i + j * nx] = arr[i0 + j0 * m.nx];
  }
  return { v, nx, nz, h };
}

// padded grid: property copy (edge replication), mask, Cerjan sponge
function gridSetup(m, N, edges, arr = m.v) {
  const { v, nx, nz, h } = sampleArr(m, arr, N), NX = nx + 2 * PAD, NZ = nz + 2 * PAD, n = NX * NZ;
  const prop = new Float64Array(n), inside = new Uint8Array(n), damp = new Float64Array(n), op = EDGEFLAGS[edges], a = 0.32 / PAD;
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NX; i++) {
    const k = i + j * NX, val = v[Math.min(nx - 1, Math.max(0, i - PAD)) + Math.min(nz - 1, Math.max(0, j - PAD)) * nx];
    let ok = 1;
    if (i < PAD) ok &= op[0]; if (i >= PAD + nx) ok &= op[1]; if (j < PAD) ok &= op[2]; if (j >= PAD + nz) ok &= op[3];
    if (i < 3 || j < 3 || i >= NX - 3 || j >= NZ - 3) ok = 0;
    ok = ok && Number.isFinite(val) && val > 0;
    inside[k] = ok ? 1 : 0; prop[k] = ok ? val : 0;
    const d = Math.max(0, PAD - i, i - (PAD + nx - 1), PAD - j, j - (PAD + nz - 1));
    damp[k] = Math.exp(-((a * d) ** 2));
  }
  let vmin = Infinity; for (const x of v) if (x > 0 && x < vmin) vmin = x;
  return { nx, nz, NX, NZ, n, h, prop, inside, damp, vmin, sampled: v };
}

function newFields(n, names) { const F = { tr: [] }; for (const k of names) F[k] = new Float64Array(n); return F; }

function buildSim(m, N, eq, ppw, edges, opts = {}) {
  if (eq === 'custom') return buildCustom(m, N, opts.eqn, ppw, edges);
  if (eq === 'elastic') return buildElastic(m, N, ppw, edges, opts.srcType || 'force');
  const g = gridSetup(m, N, edges), vmax = m.vhi;
  const dt = eq === 'wave' ? 0.5 * g.h / vmax : 0.15 * g.h * g.h / vmax;
  const f0 = eq === 'wave' ? g.vmin / (2.5 * ppw * g.h) : 0;
  const s = Object.assign(g, { eq, dt, f0, t0: f0 ? 1.2 / f0 : 0, vmax, src: [PAD + (g.nx >> 1), PAD + (g.nz >> 1)], recs: [], t: 0, it: 0, F: {} });
  s.schemes = Object.assign({ OPT: 'OPT3', CONV: 'CONV3' }, opts.schemes || {});
  for (const k of SCH) { s.F[k] = newFields(g.n, eq === 'wave' ? ['u', 'uo', 'un', 'acc', 'tmp', 'b', 'd', 'e', 'g1', 'g2', 'gx', 'gz'] : ['u', 'uo', 'un', 'acc', 'tmp']); }
  return s;
}

const km2idx = (s, x, z) => [Math.min(s.nx - 1, Math.max(0, Math.floor(x / s.h))) + PAD, Math.min(s.nz - 1, Math.max(0, Math.floor(z / s.h))) + PAD];
function addReceiver(s, x, z) { s.recs.push(km2idx(s, x, z)); for (const k of SCH) s.F[k].tr.push(new Array(Math.min(s.it, MAXS)).fill(0)); }
function clearReceivers(s) { s.recs = []; for (const k of SCH) s.F[k].tr = []; }
function restart(s) { s.t = 0; s.it = 0; for (const k of SCH) { const f = s.F[k]; for (const [nm, a] of Object.entries(f)) if (a instanceof Float64Array) a.fill(0); f.tr = f.tr.map(() => []); } }
function addHeat(s, x, z, amp = 1, sig = 3) {
  const [ic, jc] = km2idx(s, x, z), R = Math.ceil(4 * sig);
  for (const k of SCH) { const u = s.F[k].u;
    for (let j = Math.max(0, jc - R); j <= Math.min(s.NZ - 1, jc + R); j++) for (let i = Math.max(0, ic - R); i <= Math.min(s.NX - 1, ic + R); i++) {
      const q = i + j * s.NX; if (s.inside[q]) u[q] += amp * Math.exp(-((i - ic) ** 2 + (j - jc) ** 2) / (2 * sig * sig)); } }
}
function paint(s, x, z, val, rad) {
  const [ic, jc] = km2idx(s, x, z), v = Math.min(s.vmax, Math.max(1e-3 * s.vmax, val));
  for (let j = Math.max(PAD, jc - rad); j <= Math.min(PAD + s.nz - 1, jc + rad); j++)
    for (let i = Math.max(PAD, ic - rad); i <= Math.min(PAD + s.nx - 1, ic + rad); i++) {
      const q = i + j * s.NX; if ((i - ic) ** 2 + (j - jc) ** 2 <= rad * rad && s.inside[q]) { s.prop[q] = v; if (s.repaint) s.repaint(q); } }
}

// ---------------------------------------------------------------- built-in wave / diffusion (true OPT)
// wave equation, four schemes (all leapfrog in time, CFL 0.5):
//   CONV3 : 3-point Laplacian (2nd order)          OPT3 : + Geller–Takeuchi predictor–corrector (3×3)
//   CONV5 : 5-point Laplacian (4th order in space) OPT5 : + time and space error cancellation:
//     a = c²L4u + Δt²/12·c⁴L4²u + Δt⁴/360·c⁶L4³u + h⁴/90·c²(∂x⁶+∂z⁶)u   (6th-order dispersion)
function lap4(s, src, dst, r0) {
  const { NX, NZ, inside, h } = s, N2 = 2 * NX, ih = 1 / (12 * h * h);
  dst.fill(0);
  for (let j = r0; j < NZ - r0; j++) for (let i = r0, k = j * NX + r0; i < NX - r0; i++, k++)
    if (inside[k]) dst[k] = (16 * (src[k + 1] + src[k - 1] + src[k + NX] + src[k - NX]) - (src[k + 2] + src[k - 2] + src[k + N2] + src[k - N2]) - 60 * src[k]) * ih;
}
function d2(s, src, dst, st, r0) {   // 3-point second difference along stride st (1 = x, NX = z)
  const { NX, NZ, h } = s, ih2 = 1 / (h * h); dst.fill(0);
  for (let j = r0; j < NZ - r0; j++) for (let i = r0, k = j * NX + r0; i < NX - r0; i++, k++) dst[k] = (src[k + st] - 2 * src[k] + src[k - st]) * ih2;
}
function stepWave(s, f, scheme) {
  const { NX, NZ, h, dt, prop: c, inside, damp } = s, ih2 = 1 / (h * h), { u, uo, un, acc, tmp } = f, n = NX * NZ;
  let a = acc;
  if (scheme === 'CONV3' || scheme === 'OPT3') {
    for (let j = 1; j < NZ - 1; j++) for (let i = 1, k = j * NX + 1; i < NX - 1; i++, k++)
      acc[k] = inside[k] ? c[k] * c[k] * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX] - 4 * u[k]) * ih2 : 0;
    if (scheme === 'OPT3') {
      for (let j = 2; j < NZ - 2; j++) for (let i = 2, k = j * NX + 2; i < NX - 2; i++, k++) {
        if (!inside[k]) { tmp[k] = 0; continue; }
        const c2 = c[k] * c[k];
        const cr = u[k + NX + 1] + u[k + NX - 1] + u[k - NX + 1] + u[k - NX - 1] - 2 * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX]) + 4 * u[k];
        const la = acc[k + 1] + acc[k - 1] + acc[k + NX] + acc[k - NX] - 4 * acc[k];
        tmp[k] = acc[k] + c2 / 6 * cr * ih2 - (h * h - c2 * dt * dt) / 12 * la * ih2;
      }
      a = tmp;
    }
  } else {
    lap4(s, u, acc, 2); for (let k = 0; k < n; k++) acc[k] *= c[k] * c[k];                     // c² L4 u
    if (scheme === 'OPT5') {
      const { b, d, e, g1, g2, gx, gz } = f;
      lap4(s, acc, b, 4); for (let k = 0; k < n; k++) b[k] *= c[k] * c[k];                     // c⁴ L4² u
      lap4(s, b, d, 6); for (let k = 0; k < n; k++) d[k] *= c[k] * c[k];                       // c⁶ L4³ u
      d2(s, u, g1, 1, 1); d2(s, g1, g2, 1, 2); d2(s, g2, gx, 1, 3);                            // ∂x⁶ u
      d2(s, u, g1, NX, 1); d2(s, g1, g2, NX, 2); d2(s, g2, gz, NX, 3);                         // ∂z⁶ u
      const h4 = h ** 4 / 90, t2 = dt * dt / 12, t4 = dt ** 4 / 360;
      for (let k = 0; k < n; k++) tmp[k] = inside[k] ? acc[k] + t2 * b[k] + t4 * d[k] + h4 * c[k] * c[k] * (gx[k] + gz[k]) : 0;
      a = tmp;
    }
  }
  for (let k = 0; k < n; k++) {
    if (inside[k]) { const g = damp[k]; un[k] = (2 * u[k] - uo[k] + dt * dt * a[k]) * g; u[k] *= g; } else un[k] = 0;
  }
  const q = s.src[0] + s.src[1] * NX;
  if (inside[q]) un[q] += dt * dt * ricker(s.t + dt, s.f0, s.t0) * ih2;
  f.uo = u; f.u = un; f.un = uo;
}

function stepDiff(s, f, opt) {
  const { NX, NZ, h, dt, prop: K, inside } = s, ih2 = 1 / (h * h), { u, un, acc, tmp } = f;
  for (let j = 1; j < NZ - 1; j++) for (let i = 1, k = j * NX + 1; i < NX - 1; i++, k++)
    acc[k] = inside[k] ? K[k] * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX] - 4 * u[k]) * ih2 : 0;
  let r = acc;
  if (opt) {
    for (let j = 2; j < NZ - 2; j++) for (let i = 2, k = j * NX + 2; i < NX - 2; i++, k++) {
      if (!inside[k]) { tmp[k] = 0; continue; }
      const cr = u[k + NX + 1] + u[k + NX - 1] + u[k - NX + 1] + u[k - NX - 1] - 2 * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX]) + 4 * u[k];
      tmp[k] = acc[k] + K[k] / 6 * cr * ih2 - (acc[k + 1] + acc[k - 1] + acc[k + NX] + acc[k - NX] - 4 * acc[k]) / 12;
    }
    r = tmp;
  }
  for (let k = 0; k < NX * NZ; k++) un[k] = inside[k] ? u[k] + dt * r[k] : 0;
  f.u = un; f.un = u;
}

// ---------------------------------------------------------------- typed equations
// Grammar: LHS "u_t" or "u_tt"; RHS a LINEAR combination of u, u_x, u_z, u_xx, u_zz, u_xz, u_t (2nd order
// only), lap(u) / ∇²u, with coefficients made of numbers, pi and c (the rock speed of the model, km/s),
// + - * / ^ and parentheses. Never evaluated as code: parsed into coefficient functions of c.
const BASIS = ['u', 'u_x', 'u_z', 'u_xx', 'u_zz', 'u_xz', 'u_t'];
const EqErr = (key, vars = {}) => Object.assign(new Error(key), { key, vars });
function parseEquation(text) {
  let s = String(text).replace(/[−–]/g, '-').replace(/[·×]/g, '*').replace(/∇\s*²\s*u|∇\s*\^\s*2\s*u|Δ\s*u/g, 'lap(u)')
    .replace(/²/g, '^2').replace(/u_zx/g, 'u_xz');
  const eq = s.split('=');
  if (eq.length !== 2) throw EqErr('err_one_equals');
  const lhs = eq[0].replace(/\s/g, '');
  const order = lhs === 'u_tt' ? 2 : lhs === 'u_t' ? 1 : 0;
  if (!order) throw EqErr('err_lhs');
  // tokens; implicit multiplication "4u_xx", "2(…)", ")(" and "c u"
  const toks = [], re = /\s*(\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+|[A-Za-z_][A-Za-z0-9_]*|[-+*/^()])/y;
  let src = eq[1], m; re.lastIndex = 0;
  while (re.lastIndex < src.length) {
    const at = re.lastIndex; m = re.exec(src);
    if (!m) { if (/^\s*$/.test(src.slice(at))) break; throw EqErr('err_token', { text: src.slice(at, at + 8).trim() }); }
    toks.push(m[1]);
  }
  const isVal = t => t && (/^[\d.]/.test(t) || /^[A-Za-z_]/.test(t) || t === ')');
  const isStart = t => t && (/^[\d.]/.test(t) || /^[A-Za-z_]/.test(t) || t === '(');
  for (let i = toks.length - 1; i > 0; i--) if (isVal(toks[i - 1]) && isStart(toks[i]) && toks[i - 1] !== 'lap') toks.splice(i, 0, '*');
  let p = 0;
  const peek = () => toks[p], next = () => toks[p++];
  const K = v => ({ c0: () => v });
  const scal = A => Object.keys(A).every(k => k === 'c0');
  const add = (A, B, sg = 1) => { const R = {}; for (const k of new Set([...Object.keys(A), ...Object.keys(B)])) { const a = A[k], b = B[k]; R[k] = a && b ? c => a(c) + sg * b(c) : a ? a : c => sg * b(c); } return R; };
  const scale = (A, f) => { const R = {}; for (const k in A) { const a = A[k]; R[k] = c => f(c) * a(c); } return R; };
  function expr() { let A = term(); while (peek() === '+' || peek() === '-') { const o = next(); A = add(A, term(), o === '+' ? 1 : -1); } return A; }
  function term() { let A = factor(); while (peek() === '*' || peek() === '/') { const o = next(), B = factor();
      if (o === '*') { if (scal(A)) A = scale(B, A.c0); else if (scal(B)) A = scale(A, B.c0); else throw EqErr('err_nonlinear'); }
      else { if (!scal(B)) throw EqErr('err_divide'); const b = B.c0; A = scale(A, c => 1 / b(c)); } }
    return A; }
  function factor() { if (peek() === '-') { next(); return scale(factor(), () => -1); } if (peek() === '+') { next(); return factor(); } return power(); }
  function power() { const A = atom(); if (peek() === '^') { next(); const B = factor(); if (!scal(A) || !scal(B)) throw EqErr('err_power'); const a = A.c0, b = B.c0; return { c0: c => a(c) ** b(c) }; } return A; }
  function atom() {
    const t = next();
    if (t === undefined) throw EqErr('err_end_early');
    if (t === '(') { const A = expr(); if (next() !== ')') throw EqErr('err_paren'); return A; }
    if (/^[\d.]/.test(t)) return K(parseFloat(t));
    if (t === 'pi') return K(Math.PI);
    if (t === 'c') return { c0: c => c };
    if (t === 'lap') { if (next() !== '(') throw EqErr('err_lap_paren'); const A = expr(); if (next() !== ')') throw EqErr('err_paren');
      const ks = Object.keys(A); if (ks.length !== 1 || ks[0] !== 'u') throw EqErr('err_lap_u'); const a = A.u; return { u_xx: a, u_zz: a }; }
    if (BASIS.includes(t)) { if (t === 'u_t' && order === 1) throw EqErr('err_ut'); return { [t]: () => 1 }; }
    throw EqErr('err_unknown', { word: t });
  }
  const R = expr();
  if (p < toks.length) throw EqErr('err_end', { text: toks.slice(p).join(' ') });
  if (R.c0) throw EqErr('err_source');
  if (!Object.keys(R).length) throw EqErr('err_no_u');
  return { order, terms: R, text: String(text).trim() };
}

// stencils: CONV = 2nd-order centred, OPT-style = 4th-order centred (leading Taylor error cancelled)
const SYM = { u: [1, 1], u_x: [1, 1.3722], u_z: [1, 1.3722], u_xx: [4, 16 / 3], u_zz: [4, 16 / 3], u_xz: [1, 1.883] }; // max |symbol|·h^order

function buildCustom(m, N, eqn, ppw, edges) {
  const g = gridSetup(m, N, edges), { n, h, prop, inside } = g, coef = {};
  let rE = 0, rO = 0, bmax = 0, smin = Infinity;
  for (const b of Object.keys(eqn.terms)) { coef[b] = new Float64Array(n); const f = eqn.terms[b];
    for (let k = 0; k < n; k++) if (inside[k]) { const v = f(prop[k]); if (!Number.isFinite(v)) throw EqErr('err_coef'); coef[b][k] = v; } }
  for (let k = 0; k < n; k++) { if (!inside[k]) continue;
    let e = 0, o = 0;
    for (const b in coef) { const a = Math.abs(coef[b][k]); if (b === 'u_t') { bmax = Math.max(bmax, a); continue; }
      const sy = SYM[b][1];
      if (b === 'u') e += a; else if (b === 'u_x' || b === 'u_z') o += a * sy / h; else e += a * sy / (h * h); }
    rE = Math.max(rE, e); rO = Math.max(rO, o);
    const s2 = Math.max(coef.u_xx ? coef.u_xx[k] : 0, coef.u_zz ? coef.u_zz[k] : 0); if (s2 > 0) smin = Math.min(smin, Math.sqrt(s2));
  }
  { let e = 0, o = 0; for (const bb in eqn.terms) { const a = Math.abs(eqn.terms[bb](m.vhi)); if (!Number.isFinite(a)) continue;   // painting may raise c to m.vhi
      if (bb === 'u_t') bmax = Math.max(bmax, a); else if (bb === 'u') e += a; else if (bb === 'u_x' || bb === 'u_z') o += a * SYM[bb][1] / h; else e += a * SYM[bb][1] / (h * h); }
    rE = Math.max(rE, e); rO = Math.max(rO, o); }
  const Lam = eqn.order === 2 ? Math.sqrt(rE) + rO + bmax : rE + rO;
  const dt = Lam > 0 ? 1.8 / Lam : 0.01;
  const f0 = eqn.order === 2 ? (Number.isFinite(smin) ? smin / (2.5 * ppw * h) : 1 / (40 * dt)) : 0;
  const names = eqn.order === 2 ? ['u', 'v', 'ku', 'kv', 'au', 'av', 'bu', 'bv', 'Lu'] : ['u', 'ku', 'au', 'bu', 'Lu'];
  const s = Object.assign(g, { eq: 'custom', eqn, coef, dt, f0, t0: f0 ? 1.2 / f0 : 0, vmax: m.vhi, src: [PAD + (g.nx >> 1), PAD + (g.nz >> 1)],
    recs: [], t: 0, it: 0, F: {}, bumpSigma: 0.4 * ppw, exploded: false });
  s.repaint = q => { for (const b in coef) coef[b][q] = eqn.terms[b](prop[q]); };
  for (const k of SCH) s.F[k] = newFields(n, names);
  return s;
}

// L u (spatial operator, without the u_t term) into out. Unrolled stencils (hot loop).
function applyL(s, u, out, o4) {
  const { NX, NZ, h, inside, coef } = s, ih = 1 / h, ih2 = ih * ih, N2 = 2 * NX;
  const cu = coef.u, cx = coef.u_x, cz = coef.u_z, cxx = coef.u_xx, czz = coef.u_zz, cxz = coef.u_xz;
  const d1z = o4 ? (m => (8 * (u[m + NX] - u[m - NX]) - (u[m + N2] - u[m - N2])) / 12) : (m => 0.5 * (u[m + NX] - u[m - NX]));
  for (let j = 2; j < NZ - 2; j++) for (let i = 2, k = j * NX + 2; i < NX - 2; i++, k++) {
    if (!inside[k]) { out[k] = 0; continue; }
    let r = 0;
    if (cu) r += cu[k] * u[k];
    if (o4) {
      if (cx) r += cx[k] * (8 * (u[k + 1] - u[k - 1]) - (u[k + 2] - u[k - 2])) / 12 * ih;
      if (cz) r += cz[k] * (8 * (u[k + NX] - u[k - NX]) - (u[k + N2] - u[k - N2])) / 12 * ih;
      if (cxx) r += cxx[k] * (16 * (u[k + 1] + u[k - 1]) - (u[k + 2] + u[k - 2]) - 30 * u[k]) / 12 * ih2;
      if (czz) r += czz[k] * (16 * (u[k + NX] + u[k - NX]) - (u[k + N2] + u[k - N2]) - 30 * u[k]) / 12 * ih2;
      if (cxz) r += cxz[k] * (8 * (d1z(k + 1) - d1z(k - 1)) - (d1z(k + 2) - d1z(k - 2))) / 12 * ih2;
    } else {
      if (cx) r += cx[k] * 0.5 * (u[k + 1] - u[k - 1]) * ih;
      if (cz) r += cz[k] * 0.5 * (u[k + NX] - u[k - NX]) * ih;
      if (cxx) r += cxx[k] * (u[k + 1] + u[k - 1] - 2 * u[k]) * ih2;
      if (czz) r += czz[k] * (u[k + NX] + u[k - NX] - 2 * u[k]) * ih2;
      if (cxz) r += cxz[k] * 0.5 * (d1z(k + 1) - d1z(k - 1)) * ih2;
    }
    out[k] = r;
  }
}

function stepCustom(s, f, o4) {
  const n = s.n, dt = s.dt, ct = s.coef.u_t, q = s.src[0] + s.src[1] * s.NX, ih2 = 1 / (s.h * s.h);
  if (s.eqn.order === 1) {
    const { u, ku, au, bu, Lu } = f;
    applyL(s, u, Lu, o4); for (let k = 0; k < n; k++) { au[k] = Lu[k]; bu[k] = u[k] + 0.5 * dt * Lu[k]; }
    applyL(s, bu, Lu, o4); for (let k = 0; k < n; k++) { au[k] += 2 * Lu[k]; bu[k] = u[k] + 0.5 * dt * Lu[k]; }
    applyL(s, bu, Lu, o4); for (let k = 0; k < n; k++) { au[k] += 2 * Lu[k]; bu[k] = u[k] + dt * Lu[k]; }
    applyL(s, bu, Lu, o4); for (let k = 0; k < n; k++) u[k] = (u[k] + dt / 6 * (au[k] + Lu[k])) * s.damp[k];
    return;
  }
  const { u, v, au, av, bu, bv, Lu } = f, t = s.t;
  const rhs = (U, V, tt, outU, outV, w, first) => { // accumulate w*f(U,V) into au/av, and outU/outV = f
    applyL(s, U, Lu, o4);
    for (let k = 0; k < n; k++) { const fu = V[k], fv = Lu[k] + (ct ? ct[k] * V[k] : 0);
      outU[k] = fu; outV[k] = fv; if (first) { au[k] = w * fu; av[k] = w * fv; } else { au[k] += w * fu; av[k] += w * fv; } }
    if (s.inside[q]) { const sv = ricker(tt, s.f0, s.t0) * ih2; outV[q] += sv; av[q] += w * sv; }
  };
  const ku = f.ku, kv = f.kv;
  rhs(u, v, t, ku, kv, 1, true);
  for (let k = 0; k < n; k++) { bu[k] = u[k] + 0.5 * dt * ku[k]; bv[k] = v[k] + 0.5 * dt * kv[k]; }
  rhs(bu, bv, t + dt / 2, ku, kv, 2, false);
  for (let k = 0; k < n; k++) { bu[k] = u[k] + 0.5 * dt * ku[k]; bv[k] = v[k] + 0.5 * dt * kv[k]; }
  rhs(bu, bv, t + dt / 2, ku, kv, 2, false);
  for (let k = 0; k < n; k++) { bu[k] = u[k] + dt * ku[k]; bv[k] = v[k] + dt * kv[k]; }
  rhs(bu, bv, t + dt, ku, kv, 1, false);
  for (let k = 0; k < n; k++) { const g = s.damp[k]; u[k] = (u[k] + dt / 6 * au[k]) * g; v[k] = (v[k] + dt / 6 * av[k]) * g; }
}

function dropBump(s, x, z) { addHeat(s, x, z, 1, Math.max(1.5, s.bumpSigma || 3)); }

// ---------------------------------------------------------------- elastic P-SV (Virieux staggered grid)
// vx(i,j)  vz(i+½,j+½)  σxx,σzz(i+½,j)  σxz(i,j+½); material at the node (toy simplification).
// Vs: from the model if it has one (PREM), else Vp/√3, and 0 (fluid) where Vp ≤ 1.6 km/s (water).
const vsRule = vp => vp <= 1.6 ? 0 : vp / Math.sqrt(3);
const rhoRule = vp => vp <= 1.6 ? 1.0 : 1.74 * vp ** 0.25;
function buildElastic(m, N, ppw, edges, srcType) {
  const g = gridSetup(m, N, edges, m.vp || m.v), { n, inside, prop } = g;
  const vsS = m.vs ? sampleArr(m, m.vs, N).v : null;
  const lam = new Float64Array(n), mu = new Float64Array(n), b = new Float64Array(n), vsA = new Float64Array(n);
  let vsmin = Infinity;
  for (let j = 0; j < g.NZ; j++) for (let i = 0; i < g.NX; i++) { const k = i + j * g.NX; if (!inside[k]) continue;
    const vp = prop[k], ii = Math.min(g.nx - 1, Math.max(0, i - PAD)), jj = Math.min(g.nz - 1, Math.max(0, j - PAD));
    let vs = vsS ? vsS[ii + jj * g.nx] : vsRule(vp); if (!(vs > 0)) vs = 0;
    const rho = vsS ? (vs > 0 ? 1.74 * vp ** 0.25 : 1.0) : rhoRule(vp);
    mu[k] = rho * vs * vs; lam[k] = rho * vp * vp - 2 * mu[k]; b[k] = 1 / rho; vsA[k] = vs;
    if (vs > 0) vsmin = Math.min(vsmin, vs); }
  let vmax = m.vhi; for (const x of prop) if (x > vmax) vmax = x;
  const dt = 0.45 * g.h / vmax;
  const smin = Number.isFinite(vsmin) ? vsmin : g.vmin, f0 = smin / (2.5 * ppw * g.h);
  const s = Object.assign(g, { eq: 'elastic', lam, mu, b, vsA, dt, f0, t0: 1.2 / f0, vmax, srcType, src: [PAD + (g.nx >> 1), PAD + (g.nz >> 1)], recs: [], t: 0, it: 0, F: {} });
  s.repaint = k => { const vp = prop[k], vs = vsRule(vp), rho = rhoRule(vp); mu[k] = rho * vs * vs; lam[k] = rho * vp * vp - 2 * mu[k]; b[k] = 1 / rho; };
  for (const k of SCH) { s.F[k] = newFields(n, ['vx', 'vz', 'sxx', 'szz', 'sxz']); s.F[k].u = s.F[k].vz; }
  return s;
}

function stepElastic(s, f, o4) {
  const { NX, NZ, h, dt, lam, mu, b, damp } = s, { vx, vz, sxx, szz, sxz } = f;
  const c1 = (o4 ? 9 / 8 : 1) / h, c2 = (o4 ? -1 / 24 : 0) / h, r = dt;
  // velocities
  for (let j = 3; j < NZ - 3; j++) for (let i = 3, k = j * NX + 3; i < NX - 3; i++, k++) {
    const bk = b[k]; if (!bk) { vx[k] = 0; vz[k] = 0; continue; }
    const dxs = c1 * (sxx[k] - sxx[k - 1]) + c2 * (sxx[k + 1] - sxx[k - 2]);
    const dzs = c1 * (sxz[k] - sxz[k - NX]) + c2 * (sxz[k + NX] - sxz[k - 2 * NX]);
    vx[k] = (vx[k] + r * bk * (dxs + dzs)) * damp[k];
    const dxz = c1 * (sxz[k + 1] - sxz[k]) + c2 * (sxz[k + 2] - sxz[k - 1]);
    const dzz = c1 * (szz[k + NX] - szz[k]) + c2 * (szz[k + 2 * NX] - szz[k - NX]);
    vz[k] = (vz[k] + r * bk * (dxz + dzz)) * damp[k];
  }
  const q = s.src[0] + s.src[1] * NX, w = ricker(s.t + dt, s.f0, s.t0) / (h * h);
  if (s.srcType === 'force' && b[q]) vz[q] += dt * b[q] * w;
  // stresses
  for (let j = 3; j < NZ - 3; j++) for (let i = 3, k = j * NX + 3; i < NX - 3; i++, k++) {
    const l = lam[k], m2 = mu[k];
    if (!b[k]) { sxx[k] = 0; szz[k] = 0; sxz[k] = 0; continue; }
    const dvx = c1 * (vx[k + 1] - vx[k]) + c2 * (vx[k + 2] - vx[k - 1]);
    const dvz = c1 * (vz[k] - vz[k - NX]) + c2 * (vz[k + NX] - vz[k - 2 * NX]);
    sxx[k] = (sxx[k] + r * ((l + 2 * m2) * dvx + l * dvz)) * damp[k];
    szz[k] = (szz[k] + r * (l * dvx + (l + 2 * m2) * dvz)) * damp[k];
    const dzvx = c1 * (vx[k + NX] - vx[k]) + c2 * (vx[k + 2 * NX] - vx[k - NX]);
    const dxvz = c1 * (vz[k] - vz[k - 1]) + c2 * (vz[k + 1] - vz[k - 2]);
    sxz[k] = (sxz[k] + r * m2 * (dzvx + dxvz)) * damp[k];
  }
  if (s.srcType === 'explosion' && b[q]) { sxx[q] += dt * w; szz[q] += dt * w; }
}

function step(s, n) {
  for (let m = 0; m < n; m++) {
    for (const k of SCH) {
      const f = s.F[k], o = k === 'OPT';
      if (s.eq === 'wave') stepWave(s, f, s.schemes[k]); else if (s.eq === 'diffusion') stepDiff(s, f, o);
      else if (s.eq === 'custom') stepCustom(s, f, o ? 1 : 0); else stepElastic(s, f, o);
      if (s.it < MAXS) s.recs.forEach((r, i) => f.tr[i].push(f.u[r[0] + r[1] * s.NX]));
    }
    s.t += s.dt; s.it++;
  }
}
