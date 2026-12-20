// flexOPT Lab — engine (M2 "Problème inverse", Jan. 2027). Claude-authored, plain JS, no dependencies.
//
// One discrete operator K(m) per PDE, written as a list of TERMS
//     K[r][c] += w · m_v[k]          (r, c: unknowns; v: material variable; k: node or cell)
// — the same structure as a flexOPT recipe exported to JSON (coefficients linear in node values).
// Everything an inverse problem needs then follows from the terms alone:
//     forward  K u,   adjoint  Kᵀ λ  (exact discrete transpose),   gradient  Σ w λ[r] u[c]  → ∂J/∂m_v[k].
//
// Time equations:   a ∂t²u + b ∂tu + K u = f     (leapfrog; first order if a ≡ 0: forward Euler)
// Frequency:        (K + iωB − ω²M) u = f        (banded LU, complex)
// Static:           K u = f                      (banded LU, Dirichlet sides and bottom)
//
// The adjoint of the TIME-STEPPING itself is exact (discrete adjoint), so Born/finite-difference and adjoint
// kernels agree to rounding — this is what the lab checks.

(function (root) {
  'use strict';

  // ---------------------------------------------------------------- grid
  function makeGrid(nx, nz, h, pad) {
    const P = pad, NX = nx + 2 * P, NZ = nz + 2 * P;
    return { nx, nz, h, P, NX, NZ, n: NX * NZ, idx: (i, j) => (i + P) + (j + P) * NX };
  }
  // distance (in cells) into the padding, 0 inside the physical domain; only absorbing sides count
  const BC_DEFAULT = { top: 'absorb', bottom: 'absorb', left: 'absorb', right: 'absorb' };
  function padDist(g, k, bc = BC_DEFAULT) {
    const i = k % g.NX, j = (k / g.NX) | 0, A = (s) => bc[s] === 'absorb';
    return Math.max(0, A('left') ? g.P - i : 0, A('right') ? i - (g.P + g.nx - 1) : 0, A('top') ? g.P - j : 0, A('bottom') ? j - (g.P + g.nz - 1) : 0);
  }
  // node kind: 0 = computed (inside, or in an absorbing pad), 1 = outside a rigid side (u = 0, couplings kept: Dirichlet),
  // 2 = outside a free side (u = 0 and every coupling across the boundary removed: zero flux / zero traction, the natural condition)
  function nodeKinds(g, bc = BC_DEFAULT) {
    const kind = new Uint8Array(g.n);
    for (let j = 0; j < g.NZ; j++) for (let i = 0; i < g.NX; i++) {
      const sides = []; if (i < g.P) sides.push('left'); if (i >= g.P + g.nx) sides.push('right'); if (j < g.P) sides.push('top'); if (j >= g.P + g.nz) sides.push('bottom');
      let k = 0; for (const s of sides) { if (bc[s] === 'free') k = 2; else if (bc[s] === 'rigid' && k < 1) k = 1; }
      kind[i + j * g.NX] = k;
    }
    return kind;
  }

  // ---------------------------------------------------------------- term operator (scalar fields)
  class TermOp {
    constructor(n, nvars) { this.n = n; this.nv = nvars; this.r = []; this.c = []; this.v = []; this.k = []; this.w = []; }
    add(r, c, v, k, w) { this.r.push(r); this.c.push(c); this.v.push(v); this.k.push(k); this.w.push(w); }
    freeze() {   // typed arrays + CSR pattern
      const T = this.r.length;
      this.r = Int32Array.from(this.r); this.c = Int32Array.from(this.c); this.v = Uint8Array.from(this.v);
      this.k = Int32Array.from(this.k); this.w = Float64Array.from(this.w);
      const slot = new Int32Array(T), cnt = new Int32Array(this.n + 1), map = new Map();
      const rows = [];
      for (let t = 0; t < T; t++) { const key = this.r[t] * this.n + this.c[t]; let s = map.get(key);
        if (s === undefined) { s = map.size; map.set(key, s); rows.push(this.r[t]); } slot[t] = s; }
      const S = map.size, order = new Int32Array(S), colOf = new Int32Array(S);
      for (const [key, s] of map) colOf[s] = key % this.n;
      for (let s = 0; s < S; s++) cnt[rows[s] + 1]++;
      for (let i = 0; i < this.n; i++) cnt[i + 1] += cnt[i];
      const fill = cnt.slice(0, this.n);
      for (let s = 0; s < S; s++) order[s] = fill[rows[s]]++;
      this.ptr = cnt; this.col = new Int32Array(S); this.val = new Float64Array(S);
      for (let s = 0; s < S; s++) this.col[order[s]] = colOf[s];
      this.slot = new Int32Array(T); for (let t = 0; t < T; t++) this.slot[t] = order[slot[t]];
      return this;
    }
    assemble(mats) {   // mats: array of Float64Array, index v
      const val = this.val; val.fill(0);
      for (let t = 0, T = this.w.length; t < T; t++) val[this.slot[t]] += this.w[t] * mats[this.v[t]][this.k[t]];
      return this;
    }
    apply(u, out) { const { ptr, col, val, n } = this;
      for (let i = 0; i < n; i++) { let s = 0; for (let p = ptr[i]; p < ptr[i + 1]; p++) s += val[p] * u[col[p]]; out[i] = s; } return out; }
    applyT(u, out) { const { ptr, col, val, n } = this; out.fill(0);
      for (let i = 0; i < n; i++) { const ui = u[i]; if (ui === 0) continue; for (let p = ptr[i]; p < ptr[i + 1]; p++) out[col[p]] += val[p] * ui; } return out; }
    // grads[v][k] += scale · Σ_terms w λ[r] u[c]
    gradAccum(lam, u, grads, scale) {
      const { r, c, v, k, w } = this;
      for (let t = 0, T = w.length; t < T; t++) { const g = grads[v[t]]; if (g) g[k[t]] += scale * w[t] * lam[r[t]] * u[c[t]]; }
    }
  }

  // −∇·(μ∇u) on a 9-point stencil, in three forms; ν = material slot of μ.
  //   scheme 'OPT' : isotropic 3×3 (axis pairs 2/3, diagonal pairs 1/3) — dispersion error isotropic
  //   scheme 'CONV': 5-point
  function addDiffusionTerms(op, g, nu, form, scheme, fieldOffset = 0, kind = null) {
    const { NX, NZ, h } = g, ih2 = 1 / (h * h), F = fieldOffset, free = (q) => kind && kind[q] === 2;
    const pairs = scheme === 'OPT' ? [[1, 0, 2 / 3], [0, 1, 2 / 3], [1, 1, 1 / 6], [-1, 1, 1 / 6]] : [[1, 0, 1], [0, 1, 1]];
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NX; i++) {
      const a = i + j * NX;
      for (const [di, dj, wp] of pairs) {
        const i2 = i + di, j2 = j + dj; if (i2 < 0 || i2 >= NX || j2 >= NZ) continue;
        const b = i2 + j2 * NX, w = wp * ih2;
        if (free(a) || free(b)) continue;
        if (form === 'div') {          // flux with μ at the mid-point = mean of the two nodes: symmetric
          for (const m of [a, b]) { op.add(F + a, F + a, nu, m, w / 2); op.add(F + a, F + b, nu, m, -w / 2);
                                    op.add(F + b, F + b, nu, m, w / 2); op.add(F + b, F + a, nu, m, -w / 2); }
        } else {                       // μ at the row node (frozen); the ∇μ·∇u part is added below
          op.add(F + a, F + a, nu, a, w); op.add(F + a, F + b, nu, a, -w);
          op.add(F + b, F + b, nu, b, w); op.add(F + b, F + a, nu, b, -w);
        }
      }
      if (form === 'expanded' && i > 0 && i < NX - 1 && j > 0 && j < NZ - 1 && !free(a) && !free(a + 1) && !free(a - 1) && !free(a + NX) && !free(a - NX)) {
        // − ∇μ·∇u, centred: −(μ_{+} − μ_{−})(u_{+} − u_{−}) / (4h²) along x and z
        for (const st of [1, NX]) {
          const p = a + st, q = a - st, w = 1 / (4 * h * h);
          op.add(F + a, F + p, nu, p, -w); op.add(F + a, F + p, nu, q, w);
          op.add(F + a, F + q, nu, p, w); op.add(F + a, F + q, nu, q, -w);
        }
      }
    }
  }
  // v·∇u, centred (advection; never self-adjoint). vx, vz material slots.
  function addAdvectionTerms(op, g, vx, vz, kind = null) {
    const { NX, NZ, h } = g;
    for (let j = 1; j < NZ - 1; j++) for (let i = 1; i < NX - 1; i++) {
      const a = i + j * NX, w = 1 / (2 * h);
      if (kind && [a, a + 1, a - 1, a + NX, a - NX].some(q => kind[q] === 2)) continue;
      op.add(a, a + 1, vx, a, w); op.add(a, a - 1, vx, a, -w);
      op.add(a, a + NX, vz, a, w); op.add(a, a - NX, vz, a, -w);
    }
  }

  // ---------------------------------------------------------------- elastic P-SV (two fields, block ordering)
  // 'div'   : bilinear (Q1) finite elements, 2×2 Gauss, λ and μ per cell = mean of its 4 nodes  → symmetric
  // 'frozen': strong form with λ, μ at the node, no derivatives of λ, μ                       → not symmetric
  let Q1 = null;
  function q1Matrices() {     // 8×8 unit-element stiffness for λ and μ (dof order: ux0 uz0 ux1 uz1 … nodes 00,10,01,11)
    if (Q1) return Q1;
    const KL = [...Array(8)].map(() => new Float64Array(8)), KM = [...Array(8)].map(() => new Float64Array(8));
    const gp = [0.5 - 0.5 / Math.sqrt(3), 0.5 + 0.5 / Math.sqrt(3)], nodes = [[0, 0], [1, 0], [0, 1], [1, 1]];
    for (const x of gp) for (const z of gp) {
      const dN = nodes.map(([a, b]) => [(a ? 1 : -1) * (b ? z : 1 - z), (b ? 1 : -1) * (a ? x : 1 - x)]);   // [dN/dx, dN/dz]
      const B = [new Float64Array(8), new Float64Array(8), new Float64Array(8)];            // εxx, εzz, 2εxz
      for (let q = 0; q < 4; q++) { B[0][2 * q] = dN[q][0]; B[1][2 * q + 1] = dN[q][1]; B[2][2 * q] = dN[q][1]; B[2][2 * q + 1] = dN[q][0]; }
      for (let p = 0; p < 8; p++) for (let q = 0; q < 8; q++) {
        KL[p][q] += 0.25 * (B[0][p] + B[1][p]) * (B[0][q] + B[1][q]);
        KM[p][q] += 0.25 * (2 * B[0][p] * B[0][q] + 2 * B[1][p] * B[1][q] + B[2][p] * B[2][q]);
      }
    }
    return (Q1 = { KL, KM });
  }
  class ElasticQ1 {           // matrix-free; vars: lam = slot vl, mu = slot vm (node arrays)
    constructor(g, vl, vm, kind = null) { this.g = g; this.n = 2 * g.n; this.vl = vl; this.vm = vm; this.kind = kind; this.ih2 = 1 / (g.h * g.h); q1Matrices(); }   // stiffness per unit area (mass is ρ per node, as in the strong forms)
    assemble(mats) { this.lam = mats[this.vl]; this.mu = mats[this.vm]; return this; }
    _cells(cb) { const { NX, NZ } = this.g, K = this.kind; for (let j = 0; j < NZ - 1; j++) for (let i = 0; i < NX - 1; i++) { const k = i + j * NX, nd = [k, k + 1, k + NX, k + NX + 1];
      if (K && nd.some(q => K[q] === 2)) continue; cb(k, nd); } }
    _dof(nd, N) { const d = new Int32Array(8); for (let q = 0; q < 4; q++) { d[2 * q] = nd[q]; d[2 * q + 1] = N + nd[q]; } return d; }
    apply(u, out) { out.fill(0); const N = this.g.n, { KL, KM } = Q1;
      this._cells((k, nd) => { const d = this._dof(nd, N);
        const l = 0.25 * this.ih2 * (this.lam[nd[0]] + this.lam[nd[1]] + this.lam[nd[2]] + this.lam[nd[3]]), m = 0.25 * this.ih2 * (this.mu[nd[0]] + this.mu[nd[1]] + this.mu[nd[2]] + this.mu[nd[3]]);
        for (let p = 0; p < 8; p++) { let s = 0; for (let q = 0; q < 8; q++) s += (l * KL[p][q] + m * KM[p][q]) * u[d[q]]; out[d[p]] += s; } });
      return out; }
    applyT(u, out) { return this.apply(u, out); }     // symmetric
    gradAccum(lam, u, grads, scale) { const N = this.g.n, { KL, KM } = Q1, gl = grads[this.vl], gm = grads[this.vm];
      this._cells((k, nd) => { const d = this._dof(nd, N); let sl = 0, sm = 0;
        for (let p = 0; p < 8; p++) { const lp = lam[d[p]]; if (lp === 0) continue; for (let q = 0; q < 8; q++) { sl += lp * KL[p][q] * u[d[q]]; sm += lp * KM[p][q] * u[d[q]]; } }
        for (let q = 0; q < 4; q++) { if (gl) gl[nd[q]] += 0.25 * this.ih2 * scale * sl; if (gm) gm[nd[q]] += 0.25 * this.ih2 * scale * sm; } }); }
    triplets(mats, push) { this.assemble(mats); const N = this.g.n, { KL, KM } = Q1;
      this._cells((k, nd) => { const d = this._dof(nd, N);
        const l = 0.25 * this.ih2 * (this.lam[nd[0]] + this.lam[nd[1]] + this.lam[nd[2]] + this.lam[nd[3]]), m = 0.25 * this.ih2 * (this.mu[nd[0]] + this.mu[nd[1]] + this.mu[nd[2]] + this.mu[nd[3]]);
        for (let p = 0; p < 8; p++) for (let q = 0; q < 8; q++) push(d[p], d[q], l * KL[p][q] + m * KM[p][q]); }); }
  }
  // strong-form P-SV with frozen λ, μ: −[(λ+2μ)∂x²ux + μ∂z²ux + (λ+μ)∂x∂z uz], and symmetrically for uz
  function addElasticFrozenTerms(op, g, vl, vm, kind = null) {
    const { NX, NZ, h, n: N } = g, ih2 = 1 / (h * h), w4 = 1 / (4 * h * h);
    for (let j = 1; j < NZ - 1; j++) for (let i = 1; i < NX - 1; i++) {
      const a = i + j * NX;
      if (kind && kind[a]) continue;      // (strong form: a free side here is only approximate)
      for (const [F, st1, st2, G] of [[0, 1, NX, N], [N, NX, 1, 0]]) {    // row field F; st1 = "own" axis (λ+2μ), st2 = other (μ)
        for (const [st, wl, wm] of [[st1, 1, 2], [st2, 0, 1]]) {
          for (const [o, s] of [[st, 1], [-st, 1], [0, -2]]) { if (wl) op.add(F + a, F + a + o, vl, a, -wl * s * ih2); op.add(F + a, F + a + o, vm, a, -wm * s * ih2); }
        }
        for (const [o, s] of [[1 + NX, 1], [-1 - NX, 1], [1 - NX, -1], [-1 + NX, -1]]) {   // (λ+μ) ∂x∂z u_other
          op.add(F + a, G + a + o, vl, a, -s * w4); op.add(F + a, G + a + o, vm, a, -s * w4);
        }
      }
    }
  }

  // ---------------------------------------------------------------- PDE catalogue
  // vars: material names (slot order); a, b: names (or null) of the ∂t², ∂t coefficients; kind: time | freq | static
  const PDES = {
    SH:        { label: 'Ondes SH / acoustiques — SH / acoustic waves', vars: ['rho', 'mu'], a: 'rho', b: null, kind: 'time', fields: 1, wave: true, coef: 'mu' },
    GPR:       { label: 'Radar géologique (Maxwell TE) — GPR', vars: ['eps', 'sig', 'nu'], a: 'eps', b: 'sig', kind: 'time', fields: 1, wave: true, coef: 'nu' },
    diffusion: { label: 'Diffusion', vars: ['c', 'K'], a: null, b: 'c', kind: 'time', fields: 1, coef: 'K' },
    advdiff:   { label: 'Advection–diffusion (méthane — methane)', vars: ['K', 'vx', 'vz'], a: null, b: null, kind: 'time', fields: 1, coef: 'K', adv: true },
    elastic:   { label: 'Ondes élastiques P-SV — elastic P-SV waves', vars: ['rho', 'lam', 'mu'], a: 'rho', b: null, kind: 'time', fields: 2, wave: true, elastic: true },
    helmholtz: { label: 'Helmholtz (fréquence — frequency)', vars: ['rho', 'mu'], a: 'rho', b: null, kind: 'freq', fields: 1, coef: 'mu' },
    static:    { label: 'Élastostatique (InSAR) — elastostatics', vars: ['lam', 'mu'], a: null, b: null, kind: 'static', fields: 2, elastic: true },
  };

  function buildOperator(pde, g, form, scheme, kind = null) {
    const P = PDES[pde], slot = Object.fromEntries(P.vars.map((v, i) => [v, i]));
    if (P.elastic) {
      if (form === 'div') return new ElasticQ1(g, slot.lam, slot.mu, kind);
      const op = new TermOp(2 * g.n, P.vars.length); addElasticFrozenTerms(op, g, slot.lam, slot.mu, kind); return op.freeze();
    }
    const op = new TermOp(g.n, P.vars.length);
    addDiffusionTerms(op, g, slot[P.coef], form, scheme, 0, kind);
    if (P.adv) addAdvectionTerms(op, g, slot.vx, slot.vz, kind);
    return op.freeze();
  }

  // ---------------------------------------------------------------- simulation object
  // model: { name: Float64Array(g.n) } on the padded grid. opts: { form, scheme, dt, nt, f0, omega }
  function makeSim(pde, g, model, opts) {
    const P = PDES[pde], S = { pde, P, g, opts, form: opts.form || 'div', scheme: opts.scheme || 'OPT' };
    const bc = Object.assign({}, BC_DEFAULT, P.kind === 'static' ? { top: 'free', left: 'rigid', right: 'rigid', bottom: 'rigid' } : {}, opts.freeTop ? { top: 'free' } : {}, opts.bc || {});
    if (P.kind === 'static') for (const k of Object.keys(bc)) if (bc[k] === 'absorb') bc[k] = k === 'top' ? 'free' : 'rigid';   // nothing to absorb in a static problem
    S.bc = bc; S.kind = P.kind === 'static' ? null : nodeKinds(g, bc);
    S.op = buildOperator(pde, g, S.form, S.scheme, S.kind);
    S.N = P.fields * g.n;
    S.inert = new Uint8Array(S.N); if (S.kind) for (let f = 0; f < P.fields; f++) for (let k = 0; k < g.n; k++) S.inert[f * g.n + k] = S.kind[k] ? 1 : 0;
    S.setModel = (m) => {
      S.model = m; S.mats = P.vars.map(v => m[v]);
      S.op.assemble(S.mats);
      // sponge: extra damping for waves, extra decay for first-order equations (open boundaries)
      const n = g.n, sp = new Float64Array(n);
      for (let k = 0; k < n; k++) { const d = g.P ? padDist(g, k, bc) : 0; sp[k] = d > 0 ? (d / g.P) ** 2 : 0; }
      S.sponge = sp;
      const A = new Float64Array(S.N), B = new Float64Array(S.N);
      for (let f = 0; f < P.fields; f++) for (let k = 0; k < n; k++) {
        const a = P.a ? m[P.a][k] : 0, b = P.b ? m[P.b][k] : (P.kind === 'time' && !P.a ? 1 : 0);
        A[f * n + k] = a; B[f * n + k] = b + (P.wave ? a * sp[k] * (opts.spongeAmp || 3 * vmaxOf(S) / (g.P * g.h)) : 0);
      }
      S.A = A; S.B = B;
      S.decay = new Float64Array(S.N);             // first-order: −γ u in the sponge
      if (!P.wave) for (let f = 0; f < P.fields; f++) for (let k = 0; k < n; k++) S.decay[f * n + k] = sp[k] * (opts.decayAmp || 0.5 / (opts.dt || 1));
    };
    S.setModel(model);
    return S;
  }
  function vmaxOf(S) {
    const m = S.model, n = S.g.n; let v = 0;
    if (S.P.elastic) { for (let k = 0; k < n; k++) v = Math.max(v, Math.sqrt((m.lam[k] + 2 * m.mu[k]) / m.rho[k])); }
    else if (S.P.wave) { const a = m[S.P.a], c = m[S.P.coef]; for (let k = 0; k < n; k++) v = Math.max(v, Math.sqrt(c[k] / a[k])); }
    return v;
  }
  function stableDt(S, cfl = 0.5) {
    const { g, model: m, P } = S; let dt = Infinity;
    if (P.wave) dt = cfl * g.h / vmaxOf(S);
    else { const n = g.n; for (let k = 0; k < n; k++) {
      const b = P.b ? m[P.b][k] : 1, K = m[P.coef][k];
      dt = Math.min(dt, 0.2 * b * g.h * g.h / Math.max(K, 1e-30));
      if (P.adv) { const v2 = m.vx[k] ** 2 + m.vz[k] ** 2; if (v2 > 0) dt = Math.min(dt, 0.9 * 2 * K / (b * v2)); } } }
    return dt;
  }

  // ---------------------------------------------------------------- time marching
  // src: [{ k: unknown index, w: Float64Array(nt) }] (force density, added to the right-hand side f)
  // rec: Int32Array of unknown indices. store: keep every field (Float32) for gradients / movies.
  //   second order:  A(u⁺ − 2u + u⁻)/dt² + B(u⁺ − u⁻)/(2dt) + K u = f
  //   first order:   B(u⁺ − u)/dt + K u + γ u = f
  function runForward(S, src, rec, nt, dt, store, onStep) { return drain(forwardGen(S, src, rec, nt, dt, store, onStep, 0)); }
  function* forwardGen(S, src, rec, nt, dt, store, onStep, every) {
    const N = S.N, A = S.A, B = S.B, second = !!S.P.a, op = S.op;
    let um = new Float64Array(N), u = new Float64Array(N), up = new Float64Array(N); const Ku = new Float64Array(N), f = new Float64Array(N);
    const tr = Array.from(rec, () => new Float64Array(nt + 1)), hist = store ? [new Float32Array(N)] : null;
    for (let n = 0; n < nt; n++) {
      f.fill(0); for (const s of src) { if (s.vec) { const a = s.w[n]; for (let i = 0; i < N; i++) f[i] += a * s.vec[i]; } else f[s.k] += s.w[n]; }
      op.apply(u, Ku);
      if (second) for (let i = 0; i < N; i++) {
        const al = A[i] / (dt * dt) + B[i] / (2 * dt), be = A[i] / (dt * dt) - B[i] / (2 * dt);
        up[i] = al > 0 ? ((2 * A[i] / (dt * dt)) * u[i] - be * um[i] - Ku[i] + f[i]) / al : 0;
      } else for (let i = 0; i < N; i++) up[i] = u[i] + dt / B[i] * (f[i] - Ku[i] - S.decay[i] * u[i]);
      if (S.inert) for (let i = 0; i < N; i++) if (S.inert[i]) up[i] = 0;
      const t = um; um = u; u = up; up = t;
      for (let r = 0; r < rec.length; r++) tr[r][n + 1] = u[rec[r]];
      if (hist) hist.push(Float32Array.from(u));
      if (onStep) onStep(n + 1, u);
      if (every && (n + 1) % every === 0) yield n + 1;
    }
    return { traces: tr, hist };
  }
  // adjoint: g(m) = ∂J/∂u^m given as [{ k, w: Float64Array(nt+1) }]; returns gradients { var: Float64Array(n) }
  //   second order:  α Λ_{m−1} = (c − Kᵀ) Λ_m − β Λ_{m+1} + g_m
  //   first order :  (B/dt) Λ_{m−1} = (B/dt − Kᵀ − γ) Λ_m + g_m
  //   dJ/dm = − Σ_n Λ_nᵀ ∂E_n/∂m
  function runAdjoint(S, adjSrc, nt, dt, hist, wantVars, onStep) { return drain(adjointGen(S, adjSrc, nt, dt, hist, wantVars, onStep, 0)); }
  function* adjointGen(S, adjSrc, nt, dt, hist, wantVars, onStep, every) {
    const N = S.N, n0 = S.g.n, A = S.A, B = S.B, second = !!S.P.a, op = S.op, P = S.P;
    const grads = S.P.vars.map(v => (wantVars.includes(v) ? new Float64Array(n0) : null));
    const ia = P.a ? P.vars.indexOf(P.a) : -1, ib = P.b ? P.vars.indexOf(P.b) : -1;
    let L1 = new Float64Array(N), L0 = new Float64Array(N), Lm = new Float64Array(N); const KtL = new Float64Array(N), gm = new Float64Array(N);
    // L0 = Λ_m, L1 = Λ_{m+1}; compute Lm = Λ_{m−1} for m = nt … 1, then use Λ_{m−1} with E_{m−1}
    for (let m = nt; m >= 1; m--) {
      gm.fill(0); for (const s of adjSrc) gm[s.k] += s.w[m];
      op.applyT(L0, KtL);
      if (second) for (let i = 0; i < N; i++) {
        const al = A[i] / (dt * dt) + B[i] / (2 * dt), be = A[i] / (dt * dt) - B[i] / (2 * dt);
        Lm[i] = al > 0 ? ((2 * A[i] / (dt * dt)) * L0[i] - KtL[i] - be * L1[i] + gm[i]) / al : 0;
      } else for (let i = 0; i < N; i++) Lm[i] = L0[i] + dt / B[i] * (gm[i] - KtL[i] - S.decay[i] * L0[i]);
      if (S.inert) for (let i = 0; i < N; i++) if (S.inert[i]) Lm[i] = 0;
      // E_{m−1} involves u^{m}, u^{m−1}, u^{m−2}
      const e = m - 1, uN = hist[e + 1], uC = hist[e], uP = e > 0 ? hist[e - 1] : null;
      const anyG = grads.some(x => x);
      if (anyG) op.gradAccum(Lm, uC, grads, -1);
      if (anyG) for (let f = 0; f < P.fields; f++) for (let k = 0; k < n0; k++) { const i = f * n0 + k; const l = Lm[i]; if (l === 0) continue;
        if (second) {
          if (ia >= 0 && grads[ia]) grads[ia][k] -= l * (uN[i] - 2 * uC[i] + (uP ? uP[i] : 0)) / (dt * dt);
          if (ib >= 0 && grads[ib]) grads[ib][k] -= l * (uN[i] - (uP ? uP[i] : 0)) / (2 * dt);
        } else if (ib >= 0 && grads[ib]) grads[ib][k] -= l * (uN[i] - uC[i]) / dt;
      }
      const t = L1; L1 = L0; L0 = Lm; Lm = t;
      if (onStep) onStep(m, L0);
      if (every && m % every === 0) yield m;
    }
    return Object.fromEntries(S.P.vars.map((v, i) => [v, grads[i]]).filter(([, g]) => g));
  }

  function drain(gen) { let r = gen.next(); while (!r.done) r = gen.next(); return r.value; }

  // ---------------------------------------------------------------- banded complex LU (frequency, static)
  // A stored by rows with half-bandwidth b: a[i][j−i+b]. No pivoting (the sponge makes A dominant enough).
  function bandSolver(N, b) {
    const W = 2 * b + 1, re = new Float64Array(N * W), im = new Float64Array(N * W);
    return {
      N, b, re, im,
      add(i, j, vr, vi = 0) { const d = j - i; if (d < -b || d > b) throw new Error('outside band'); re[i * W + d + b] += vr; im[i * W + d + b] += vi; },
      setDirichlet(i) { for (let d = 0; d < W; d++) { re[i * W + d] = 0; im[i * W + d] = 0; } re[i * W + b] = 1; },
      factor() {
        for (let k = 0; k < N; k++) {
          const pr = re[k * W + b], pi = im[k * W + b], pd = pr * pr + pi * pi;
          for (let i = k + 1; i <= Math.min(N - 1, k + b); i++) {
            const o = i * W + (k - i) + b; const ar = re[o], ai = im[o]; if (ar === 0 && ai === 0) continue;
            const lr = (ar * pr + ai * pi) / pd, li = (ai * pr - ar * pi) / pd; re[o] = lr; im[o] = li;
            for (let j = k + 1; j <= Math.min(N - 1, k + b); j++) {
              const ok = k * W + (j - k) + b, oi = i * W + (j - i) + b; const ur = re[ok], ui = im[ok]; if (ur === 0 && ui === 0) continue;
              re[oi] -= lr * ur - li * ui; im[oi] -= lr * ui + li * ur;
            }
          }
        }
        return this;
      },
      solve(br, bi) {   // in place
        for (let i = 0; i < N; i++) for (let k = Math.max(0, i - b); k < i; k++) { const o = i * W + (k - i) + b, lr = re[o], li = im[o];
          br[i] -= lr * br[k] - li * bi[k]; bi[i] -= lr * bi[k] + li * br[k]; }
        for (let i = N - 1; i >= 0; i--) { for (let j = i + 1; j <= Math.min(N - 1, i + b); j++) { const o = i * W + (j - i) + b, ur = re[o], ui = im[o];
          br[i] -= ur * br[j] - ui * bi[j]; bi[i] -= ur * bi[j] + ui * br[j]; }
          const o = i * W + b, pr = re[o], pi = im[o], pd = pr * pr + pi * pi, xr = br[i], xi = bi[i];
          br[i] = (xr * pr + xi * pi) / pd; bi[i] = (xi * pr - xr * pi) / pd; }
        return [br, bi];
      },
    };
  }
  // unknown ordering for band solvers: interleave fields per node so the bandwidth stays ~ fields·NX
  function permute(S) { const n = S.g.n, F = S.P.fields; return { to: (i) => F * (i % n) + ((i / n) | 0), from: (p) => (p % F) * n + ((p / F) | 0) }; }

  // assemble A = K + iωB − ω²M (freq) or K (static, Dirichlet on sides and bottom); transpose=true for the adjoint
  // ext (optional): { w2, w1, spAmp } replaces ω² in the mass term, ω in the damping term, and 3ω in the sponge
  // (used to match the time-domain leapfrog exactly: w2 = (2 sin(ωdt/2)/dt)², w1 = sin(ωdt)/dt, spAmp = the time sponge)
  function assembleBand(S, omega, transpose, ext = null) {
    const g = S.g, F = S.P.fields, N = S.N, perm = permute(S), b = F * (g.NX + 1) + F;
    const L = bandSolver(N, b);
    const push = (r, c, v) => { const R = perm.to(r), C = perm.to(c); transpose ? L.add(C, R, v) : L.add(R, C, v); };
    if (S.op.triplets) S.op.triplets(S.mats, push);
    else { const { ptr, col, val } = S.op; for (let i = 0; i < N; i++) for (let p = ptr[i]; p < ptr[i + 1]; p++) push(i, col[p], val[p]); }
    if (S.P.kind === 'freq') for (let i = 0; i < N; i++) {
      const k = i % g.n, w2 = ext ? ext.w2 : omega * omega, w1 = ext ? ext.w1 : omega, sp = S.sponge[k] * (ext ? ext.spAmp : 3 * omega);
      const im = w1 * (S.B[i] + S.A[i] * sp);
      L.add(perm.to(i), perm.to(i), -w2 * S.A[i], im);
    }
    if (S.P.kind === 'static') { const fixed = (s) => S.bc[s] !== 'free' && !(S.opts.fixSides === false && (s === 'left' || s === 'right'));
      for (let i = 0; i < N; i++) { const k = i % g.n, x = k % g.NX, z = (k / g.NX) | 0;
        if ((z === g.NZ - 1 && fixed('bottom')) || (z === 0 && fixed('top')) || (x === 0 && fixed('left')) || (x === g.NX - 1 && fixed('right'))) L.setDirichlet(perm.to(i)); } }
    if (S.inert) for (let i = 0; i < N; i++) if (S.inert[i]) L.setDirichlet(perm.to(i));
    return { L: L.factor(), perm };
  }
  // solve for a right-hand side given as [{k, re, im}] in natural ordering; returns {re, im} natural ordering
  function bandSolve(LP, S, rhs) {
    const N = S.N, br = new Float64Array(N), bi = new Float64Array(N);
    for (const s of rhs) { const p = LP.perm.to(s.k); br[p] += s.re; bi[p] += s.im || 0; }
    LP.L.solve(br, bi);
    const ur = new Float64Array(N), ui = new Float64Array(N);
    for (let p = 0; p < N; p++) { const i = LP.perm.from(p); ur[i] = br[p]; ui[i] = bi[p]; }
    return { re: ur, im: ui };
  }
  // gradient for freq/static: dJ/dm = −Re( Λᵀ ∂A/∂m u ),  Aᵀ Λ = Rᵀ conj(r)
  function gradBand(S, omega, u, lam, wantVars) {
    const n0 = S.g.n, P = S.P, grads = P.vars.map(v => (wantVars.includes(v) ? new Float64Array(n0) : null));
    // real and imaginary parts separately through the (real) term structure: Re(Λᵀ K u) = ΛrᵀKur − ΛiᵀKui
    S.op.gradAccum(lam.re, u.re, grads, -1); S.op.gradAccum(lam.im, u.im, grads, +1);
    if (P.kind === 'freq' && P.a) { const ia = P.vars.indexOf(P.a); if (grads[ia]) for (let i = 0; i < S.N; i++) {
      const k = i % n0, sp = S.sponge[k] * 3 * omega;   // ∂A/∂a = −ω² + iω·sp
      grads[ia][k] -= (-omega * omega) * (lam.re[i] * u.re[i] - lam.im[i] * u.im[i]) - omega * sp * (lam.re[i] * u.im[i] + lam.im[i] * u.re[i]);
    } }
    return Object.fromEntries(P.vars.map((v, i) => [v, grads[i]]).filter(([, g]) => g));
  }

  // ---------------------------------------------------------------- small helpers
  const ricker = (t, f0, t0) => { const a = (Math.PI * f0 * (t - t0)) ** 2; return (1 - 2 * a) * Math.exp(-a); };
  // source time functions: 'ricker' (f0 = peak frequency, zero mean), 'gauss' (bell of width ~1/(2 f0), non-zero mean),
  // 'box' (indicator function: 1 on [t1, t1 + 1/f0], sharp edges, so its spectrum ~ sinc never stops)
  function wavelet(nt, dt, f0, kind = 'ricker') {
    const w = new Float64Array(nt), t0 = 1.2 / f0, t1 = 0.1 / f0, T = 1 / f0;
    for (let n = 0; n < nt; n++) { const t = n * dt;
      w[n] = kind === 'ricker' ? ricker(t, f0, t0) : kind === 'box' ? (t >= t1 && t < t1 + T ? 1 : 0) : Math.exp(-(((t - t0) * f0 * 2) ** 2)); }
    return w;
  }
  function uniformModel(g, values) { const m = {}; for (const [k, v] of Object.entries(values)) m[k] = new Float64Array(g.n).fill(v); return m; }
  function cloneModel(m) { const c = {}; for (const [k, v] of Object.entries(m)) c[k] = Float64Array.from(v); return c; }

  // 2-D plane-strain analogue of the Mogi source (pressurised cylinder of area change ΔA at depth d):
  //   uz = 2(1−ν) ΔA d / (π (x²+d²)),  ux = 2(1−ν) ΔA x / (π (x²+d²))
  function mogi2D(x, x0, d, dA, nu = 0.25) { const r2 = (x - x0) ** 2 + d * d, c = 2 * (1 - nu) * dA / (Math.PI * r2); return { ux: c * (x - x0), uz: c * d }; }

  const LabEngine = { makeGrid, padDist, TermOp, PDES, buildOperator, makeSim, stableDt, vmaxOf, runForward, runAdjoint, forwardGen, adjointGen, drain,
    bandSolver, assembleBand, bandSolve, gradBand, wavelet, ricker, uniformModel, cloneModel, mogi2D, q1Matrices };
  if (typeof module !== 'undefined' && module.exports) module.exports = LabEngine; else root.LabEngine = LabEngine;
})(typeof window !== 'undefined' ? window : globalThis);
