  // ---- toy acoustic full-waveform inversion (FWI), 2-D, 2nd order in time and space, sponge edges.
  // u_tt = c² lap(u) + s.  Misfit J = ½ Σ (syn − obs)².  Gradient by the adjoint (residuals sent back in
  // reversed time), steepest descent with a short parabolic line search.  Everything is a generator so the
  // page stays responsive (the caller runs it in small time slices).
  const FWI = {};
  {
    const PADN = 14;
    FWI.setup = function (o) {
      // o: { nx, nz, h, vtrue, vstart (Float64Array, inner grid), mask (Uint8Array), shots: [[i, j]], geos: [[i, j]], ppw }
      const { nx, nz, h, mask } = o, P = PADN, NX = nx + 2 * P, NZ = nz + 2 * P, N = NX * NZ, nin = nx * nz;
      let vmin = Infinity, vmax = 0, sl = 0, cnt = 0;
      for (let k = 0; k < nin; k++) if (mask[k]) for (const v of [o.vtrue[k], o.vstart[k]]) { vmin = Math.min(vmin, v); vmax = Math.max(vmax, v); sl += 1 / v; cnt++; }
      const vharm = cnt / sl, f0 = vmin / (o.ppw * h), dt = 0.45 * h / (1.3 * vmax);
      const tmax = 1.3 * Math.hypot(nx, nz) * h / vharm + 1.5 / f0, nt = Math.ceil(tmax / dt);
      const pk = (i, j) => (j + P) * NX + i + P;
      // nearest inside cell (BFS) for every padded cell, and the distance into the sponge
      const near = new Int32Array(N).fill(-1), dist = new Float32Array(N).fill(1e9), q = [];
      for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) if (mask[i + j * nx]) { const k = pk(i, j); near[k] = i + j * nx; dist[k] = 0; q.push(k); }
      for (let a = 0; a < q.length; a++) { const k = q[a], x = k % NX, y = (k / NX) | 0;
        for (const [dx, dy] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { const X = x + dx, Y = y + dy; if (X < 0 || Y < 0 || X >= NX || Y >= NZ) continue;
          const k2 = Y * NX + X; if (near[k2] < 0) { near[k2] = near[k]; dist[k2] = dist[k] + 1; q.push(k2); } } }
      const sponge = [], damp = [];
      for (let k = 0; k < N; k++) if (dist[k] > 0) { sponge.push(k); damp.push(Math.exp(-((0.035 * Math.min(dist[k], P)) ** 2))); }
      const t0 = 1.2 / f0, wav = new Float32Array(nt), amp = dt * dt / (h * h);
      for (let n = 0; n < nt; n++) { const a = (Math.PI * f0 * (n * dt - t0)) ** 2; wav[n] = amp * (1 - 2 * a) * Math.exp(-a); }
      return { nx, nz, h, P, NX, NZ, N, nin, mask, near, pk, sponge: Int32Array.from(sponge), damp: Float32Array.from(damp), nt, dt, f0, vmin, vmax, wav,
        vref: vharm, shots: o.shots.map(([i, j]) => pk(i, j)), geos: o.geos.map(([i, j]) => pk(i, j)), shotsIJ: o.shots, geosIJ: o.geos, amp };
    };
    // (c dt / h)² on the padded grid from an inner velocity
    function coef(S, v) { const a = new Float32Array(S.N), r = S.dt / S.h; for (let k = 0; k < S.N; k++) { const c = v[S.near[k]]; a[k] = c * c * r * r; } return a; }
    // inner index list (padded index of each inner cell)
    function innerIdx(S) { if (!S.inner) { S.inner = new Int32Array(S.nin); for (let j = 0; j < S.nz; j++) for (let i = 0; i < S.nx; i++) S.inner[i + j * S.nx] = S.pk(i, j); } return S.inner; }

    // one propagation: injections [{k, s: Float32Array(nt)}], records at padded indices rec; optional store of the
    // inner field after every step (Float32Array(nt*nin)); yields every `every` steps (with the field when show)
    function* prop(S, a, inj, rec, store, every, show) {
      const { NX, NZ, N, nt, sponge, damp } = S, ins = store ? innerIdx(S) : null, nin = S.nin;
      let uo = new Float32Array(N), u = new Float32Array(N), un = new Float32Array(N);
      const tr = new Float32Array(rec.length * nt);
      for (let n = 0; n < nt; n++) {
        for (let j = 1; j < NZ - 1; j++) { const r = j * NX; for (let i = 1; i < NX - 1; i++) { const k = r + i, uk = u[k];
          un[k] = 2 * uk - uo[k] + a[k] * (u[k - 1] + u[k + 1] + u[k - NX] + u[k + NX] - 4 * uk); } }
        for (const q of inj) un[q.k] += q.s[n];
        for (let m = 0; m < sponge.length; m++) { const k = sponge[m], w = damp[m]; un[k] *= w; u[k] *= w; }
        const t = uo; uo = u; u = un; un = t;
        for (let r = 0; r < rec.length; r++) tr[r * nt + n] = u[rec[r]];
        if (store) { const off = n * nin; for (let m = 0; m < nin; m++) store[off + m] = u[ins[m]]; }
        if (every && n % every === every - 1) yield show ? { n, u } : n;
      }
      return tr;
    }

    // observed data in the hidden (true) model; the first shot can be shown while it runs
    FWI.observe = function* (S, vtrue, show) {
      const a = coef(S, vtrue), obs = [];
      for (let s = 0; s < S.shots.length; s++) {
        const it = prop(S, a, [{ k: S.shots[s], s: S.wav }], S.geos, null, show && s === 0 ? 4 : 64, show && s === 0);
        let r; while (!(r = it.next()).done) yield Object.assign({ shot: s, ns: S.shots.length }, typeof r.value === 'object' ? r.value : { n: r.value });
        obs.push(r.value);
      }
      return obs;
    };
    // misfit only
    FWI.misfit = function* (S, v, obs) {
      const a = coef(S, v); let J = 0;
      for (let s = 0; s < S.shots.length; s++) {
        const it = prop(S, a, [{ k: S.shots[s], s: S.wav }], S.geos, null, 64); let r; while (!(r = it.next()).done) yield { shot: s };
        const syn = r.value; for (let m = 0; m < syn.length; m++) J += 0.5 * (syn[m] - obs[s][m]) ** 2;
      }
      return J;
    };
    // gradient dJ/dc on the inner grid, misfit and the synthetics of shot 0; illumination for the preconditioner
    FWI.gradient = function* (S, v, obs) {
      const a = coef(S, v), { nt, nin } = S, g = new Float64Array(nin), E = new Float64Array(nin), U = new Float32Array(nt * nin);
      let J = 0, syn0 = null;
      for (let s = 0; s < S.shots.length; s++) {
        let it = prop(S, a, [{ k: S.shots[s], s: S.wav }], S.geos, U, 64), r;
        while (!(r = it.next()).done) yield { shot: s, part: 0 };
        const syn = r.value; if (s === 0) syn0 = syn;
        const inj = S.geos.map((k, i) => { const res = new Float32Array(nt);
          for (let n = 0; n < nt; n++) { const d = syn[i * nt + n] - obs[s][i * nt + n]; J += 0.5 * d * d; res[nt - 1 - n] = d * S.amp; } return { k, s: res }; });
        // adjoint field λ (reversed time); g += λ(t) · ∂(c²)… = λ · u_tt · 2/c
        const ins = innerIdx(S); let m = 0;
        it = prop(S, a, inj, [], null, 1, true);
        while (!(r = it.next()).done) { const lam = r.value.u, n = nt - 1 - m; m++;
          if (n < 1 || n > nt - 2) continue;
          const o0 = (n - 1) * nin, o1 = n * nin, o2 = (n + 1) * nin;
          for (let q = 0; q < nin; q++) { const l = lam[ins[q]]; if (l) g[q] += l * (U[o2 + q] - 2 * U[o1 + q] + U[o0 + q]); E[q] += U[o1 + q] * U[o1 + q]; }
          if (m % 64 === 0) yield { shot: s, part: 1 };
        }
      }
      for (let q = 0; q < nin; q++) g[q] *= 2 / v[q];
      return { g, E, J, syn0 };
    };
    // descent direction: −g, preconditioned by the illumination, muted near shots/receivers and outside, smoothed, max |d| = 1
    FWI.direction = function (S, grad) {
      const { nx, nz, nin, mask } = S, d = new Float64Array(nin);
      let Em = 0; for (let q = 0; q < nin; q++) Em = Math.max(Em, grad.E[q]);
      for (let q = 0; q < nin; q++) d[q] = mask[q] ? -grad.g[q] / (grad.E[q] + 0.02 * Em) : 0;
      for (const [i0, j0] of [...S.shotsIJ, ...S.geosIJ]) for (let j = j0 - 2; j <= j0 + 2; j++) for (let i = i0 - 2; i <= i0 + 2; i++)
        if (i >= 0 && j >= 0 && i < nx && j < nz) d[i + j * nx] *= ((i - i0) ** 2 + (j - j0) ** 2) / 8 > 1 ? 1 : ((i - i0) ** 2 + (j - j0) ** 2) / 8;
      const sm = new Float64Array(nin);
      for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) { const q = i + j * nx; if (!mask[q]) continue; let s = 0, w = 0;
        for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) { const I = i + di, J = j + dj; if (I < 0 || J < 0 || I >= nx || J >= nz || !mask[I + J * nx]) continue; const ww = di || dj ? 1 : 2; s += ww * d[I + J * nx]; w += ww; }
        sm[q] = s / w; }
      let mx = 0; for (let q = 0; q < nin; q++) mx = Math.max(mx, Math.abs(sm[q]));
      if (mx > 0) for (let q = 0; q < nin; q++) sm[q] /= mx;
      return sm;
    };
    // one steepest-descent step from v (in place) with a parabola through J(0), J(ε), J(2ε); returns the new misfit estimate
    FWI.step = function* (S, st, obs) {
      if (!st.grad) { st.grad = yield* FWI.gradient(S, st.v, obs); st.J = st.grad.J; if (st.J0 == null) st.J0 = st.J; }
      const d = FWI.direction(S, st.grad), v = st.v, eps = st.eps * S.vref, trial = e => v.map((c, q) => S.mask[q] ? Math.min(2 * S.vmax, Math.max(0.5 * S.vmin, c + e * d[q])) : c);
      const J0 = st.J, J1 = yield* FWI.misfit(S, trial(eps), obs), J2 = yield* FWI.misfit(S, trial(2 * eps), obs);
      let al, Jn;
      const A = (J2 - 2 * J1 + J0) / (2 * eps * eps), B = (4 * J1 - J2 - 3 * J0) / (2 * eps);
      if (J1 >= J0 && J2 >= J0) { al = eps / 4; st.eps *= 0.4; Jn = null; }
      else if (A > 0) { al = Math.min(3 * eps, Math.max(0.2 * eps, -B / (2 * A))); Jn = J0 + B * al + A * al * al; }
      else { al = 2 * eps; Jn = J2; }
      if (al > 1.8 * eps) st.eps *= 1.5; else if (al < 0.6 * eps) st.eps *= 0.7;
      st.v = trial(al); st.grad = null; st.k++;
      return Jn;
    };
  }
