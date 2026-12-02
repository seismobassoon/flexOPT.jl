// ---------------------------------------------------------------- inside a planet: convection and dynamo
// Both are LINEAR problems, solved twice on the same grid: OPT-style (4th-order stencils) and CONV (2nd order).
//
// convect : linearised Rayleigh–Bénard onset, infinite Prandtl (mantle), free-slip walls, periodic in x
//           (same equations as famousEquations "2DrayleighBenardLinear"):
//             ∂tθ + ∂xψ − ∇²θ = 0,  ∇²ψ + ω = 0,  ∇²ω + Ra ∂xθ = 0
//           With walls θ = ψ = ω = 0 the discrete operators (2nd and 4th order, odd ghosts) are diagonal on
//           e^{ikx} sin(mπz), so every grid mode evolves EXACTLY as e^{σt}, σ = Ra Kx²/L² − L, where Kx and L
//           are the discrete symbols of ∂x and −∇². Exact: Kx = k, L = k² + m²π²; onset at Ra = 27π⁴/4 ≈ 657.5.
// dynamo  : 1-D Parker αΩ mean-field dynamo on colatitude x ∈ [0, π], A = B = 0 at the poles:
//             ∂tA = D cos(x) B / (1 + qB²) + ∂²A/∂x²,   ∂tB = ∂A/∂x + ∂²B/∂x²   (q = 0: linear)
//           RK4 in time; reference run with 128 points (4th order).
const DEEP = (() => {
  const RA_C = 27 * Math.PI ** 4 / 4, WC = 2 * Math.SQRT2;           // box = one critical wavelength (2 cells)
  const sym = (k, h, o) => { const t = k * h;                        // [∂x symbol, −∂xx symbol]
    if (o === 0) return [k, k * k];
    if (o === 2) return [Math.sin(t) / h, (2 - 2 * Math.cos(t)) / (h * h)];
    return [(8 * Math.sin(t) - Math.sin(2 * t)) / (6 * h), (30 - 32 * Math.cos(t) + 2 * Math.cos(2 * t)) / (12 * h * h)]; };
  const ORD = { OPT: 4, CONV: 2, REF: 0 };
  const S = { kind: null, t: 0, hist: { OPT: [], CONV: [], REF: [] }, cols: { OPT: [], CONV: [] }, quench: 0 };
  let rng = 1; const rnd = () => (rng = (rng * 16807) % 2147483647) / 2147483647 - 0.5;

  // ---------- convection
  function convSetup(N, Ra) {
    const nz = N - 1, hz = 1 / N, nx = Math.max(4, Math.round(WC * N)), hx = WC / nx, modes = [];
    for (let q = 0; q <= nx >> 1; q++) for (let m = 1; m <= nz; m++) {
      const kx = 2 * Math.PI * q / WC, md = { q, m, kx, sig: {}, psi: {} };
      for (const k in ORD) { const [Kx, Lx] = sym(kx, hx, ORD[k]), [, Lz] = sym(m * Math.PI, hz, ORD[k]), L = Lx + Lz;
        md.sig[k] = Ra * Kx * Kx / (L * L) - L; md.psi[k] = Ra * Kx / (L * L); }               // ψ̂ = i·psi·θ̂
      modes.push(md); }
    rng = 12345; const M = modes.length, F = {};
    const c0 = modes.map(md => md.q === 0 ? [rnd(), 0] : [rnd() / (md.q + md.m) ** 2, rnd() / (md.q + md.m) ** 2]);
    for (const k in ORD) { const cr = new Float64Array(M), ci = new Float64Array(M); c0.forEach(([a, b], i) => { cr[i] = a; ci[i] = b; }); F[k] = { cr, ci, logA: 0 }; renorm(F[k]); }
    Object.assign(S, { kind: 'convect', N, Ra, nx, nz, hx, hz, modes, F, t: 0, dtF: 0.002, W: WC, D: 1 });
    S.sigma = {}; for (const k in ORD) S.sigma[k] = Math.max(...modes.map(md => md.sig[k]));
    S.hist = { OPT: [[0, 0]], CONV: [[0, 0]], REF: [[0, 0]] };
  }
  function renorm(f) { let n = 0; for (let i = 0; i < f.cr.length; i++) n += f.cr[i] ** 2 + f.ci[i] ** 2; n = Math.sqrt(n) || 1e-300;
    for (let i = 0; i < f.cr.length; i++) { f.cr[i] /= n; f.ci[i] /= n; } f.logA += Math.log(n); }
  function convStep(nf) {
    const dt = S.dtF * nf;
    for (const k in ORD) { const f = S.F[k]; S.modes.forEach((md, i) => { const g = Math.exp(md.sig[k] * dt); f.cr[i] *= g; f.ci[i] *= g; }); renorm(f); }
    S.t += dt; for (const k in ORD) { S.hist[k].push([S.t, S.F[k].logA]); if (S.hist[k].length > 3000) S.hist[k].shift(); }
  }
  function convField(k, psiToo) {   // θ (and ψ) on the grid nodes, walls included: (nz+2) rows × nx columns
    const { nx, nz, hx, hz, modes } = S, f = S.F[k], th = new Float64Array(nx * (nz + 2)), ps = psiToo ? new Float64Array(nx * (nz + 2)) : null;
    const row = new Float64Array(nx), prow = new Float64Array(nx);
    for (let m = 1; m <= nz; m++) { row.fill(0); prow.fill(0);
      modes.forEach((md, i) => { if (md.m !== m) return; const w = md.q === 0 || 2 * md.q === nx ? 1 : 2;
        for (let ix = 0; ix < nx; ix++) { const a = md.kx * ix * hx, co = Math.cos(a), si = Math.sin(a);
          row[ix] += w * (f.cr[i] * co - f.ci[i] * si);
          if (ps) prow[ix] -= w * md.psi[k] * (f.cr[i] * si + f.ci[i] * co); } });            // Re(i·c·e^{ia})
      for (let j = 1; j <= nz; j++) { const s = Math.sin(m * Math.PI * j * hz); for (let ix = 0; ix < nx; ix++) { th[ix + j * nx] += row[ix] * s; if (ps) ps[ix + j * nx] += prow[ix] * s; } } }
    return { th, ps };
  }
  // ---------- dynamo
  function dynMk(N, ord, amp) { const h = Math.PI / (N + 1), x = new Float64Array(N), A = new Float64Array(N), B = new Float64Array(N);
    for (let i = 0; i < N; i++) { x[i] = (i + 1) * h; A[i] = amp * Math.sin(x[i]); B[i] = amp * Math.sin(2 * x[i]); }
    return { N, ord, h, x, A, B, k: [...Array(8)].map(() => new Float64Array(N)), tA: new Float64Array(N), tB: new Float64Array(N), logA: Math.log(amp) }; }
  const gh = (u, i, N) => i < 0 ? (i === -1 ? 0 : -u[-i - 2]) : i >= N ? (i === N ? 0 : -u[2 * N - i]) : u[i];
  function dynRhs(s, A, B, D, q, dA, dB) { const { N, h, ord, x } = s, h2 = h * h;
    for (let i = 0; i < N; i++) { const a1 = gh(A, i - 1, N), a2 = gh(A, i + 1, N), b1 = gh(B, i - 1, N), b2 = gh(B, i + 1, N); let Ax, Axx, Bxx;
      if (ord === 2) { Ax = (a2 - a1) / (2 * h); Axx = (a2 - 2 * A[i] + a1) / h2; Bxx = (b2 - 2 * B[i] + b1) / h2; }
      else { const a0 = gh(A, i - 2, N), a3 = gh(A, i + 2, N), b0 = gh(B, i - 2, N), b3 = gh(B, i + 2, N);
        Ax = (-a3 + 8 * a2 - 8 * a1 + a0) / (12 * h); Axx = (-a3 + 16 * a2 - 30 * A[i] + 16 * a1 - a0) / (12 * h2); Bxx = (-b3 + 16 * b2 - 30 * B[i] + 16 * b1 - b0) / (12 * h2); }
      const b = B[i]; dA[i] = D * Math.cos(x[i]) * b / (1 + q * b * b) + Axx; dB[i] = Ax + Bxx; } }
  function dynAdvance(s, D, q, T) { const N = s.N, n = Math.max(1, Math.ceil(T / (0.2 * s.h * s.h / (s.ord === 4 ? 1.4 : 1)))), dt = T / n, { k, tA, tB, A, B } = s;
    for (let st = 0; st < n; st++) { dynRhs(s, A, B, D, q, k[0], k[1]);
      for (let i = 0; i < N; i++) { tA[i] = A[i] + .5 * dt * k[0][i]; tB[i] = B[i] + .5 * dt * k[1][i]; } dynRhs(s, tA, tB, D, q, k[2], k[3]);
      for (let i = 0; i < N; i++) { tA[i] = A[i] + .5 * dt * k[2][i]; tB[i] = B[i] + .5 * dt * k[3][i]; } dynRhs(s, tA, tB, D, q, k[4], k[5]);
      for (let i = 0; i < N; i++) { tA[i] = A[i] + dt * k[4][i]; tB[i] = B[i] + dt * k[5][i]; } dynRhs(s, tA, tB, D, q, k[6], k[7]);
      for (let i = 0; i < N; i++) { A[i] += dt / 6 * (k[0][i] + 2 * k[2][i] + 2 * k[4][i] + k[6][i]); B[i] += dt / 6 * (k[1][i] + 2 * k[3][i] + 2 * k[5][i] + k[7][i]); } }
    let nr = 0; for (let i = 0; i < N; i++) nr += A[i] * A[i] + B[i] * B[i]; nr = Math.sqrt(nr * s.h) || 1e-300;
    if (!q) { s.logA += Math.log(nr); for (let i = 0; i < N; i++) { A[i] /= nr; B[i] /= nr; } } else s.logA = Math.log(nr); }
  function dynSetup(N, Dn, quench) {
    const amp = quench ? 0.05 : 1, D = -Dn;
    Object.assign(S, { kind: 'dynamo', N, Dn, D, quench, t: 0, dtF: 12 * Math.pow(Dn, -0.6) / 60, W: 2, D_: 1,
      F: { OPT: dynMk(N, 4, amp), CONV: dynMk(N, 2, amp), REF: dynMk(128, 4, amp) } });
    S.hist = { OPT: [], CONV: [], REF: [] }; S.cols = { OPT: [], CONV: [] };
  }
  function dynStep(nf) {
    for (let r = 0; r < nf; r++) { for (const k in ORD) { dynAdvance(S.F[k], S.D, S.quench, S.dtF); S.hist[k].push([S.t + S.dtF, S.F[k].logA]); if (S.hist[k].length > 4000) S.hist[k].shift(); }
      S.t += S.dtF;
      const top = Math.max(S.F.OPT.logA, S.F.CONV.logA);
      for (const k of ['OPT', 'CONV']) { const f = S.F[k], col = Float32Array.from(f.B), sc = S.quench ? 1 : Math.exp(f.logA - top); for (let i = 0; i < col.length; i++) col[i] *= sc; S.cols[k].push(col); if (S.cols[k].length > 300) S.cols[k].shift(); } }
  }
  function rate(k) { const H = S.hist[k]; if (H.length < 30) return NaN; const a = Math.floor(H.length * 0.5); let sx = 0, sy = 0, sxx = 0, sxy = 0, n = 0;
    for (let i = a; i < H.length; i++) { const [x, y] = H[i]; sx += x; sy += y; sxx += x * x; sxy += x * y; n++; } return (n * sxy - sx * sy) / (n * sxx - sx * sx); }
  function sigmaOf(k) { return S.kind === 'convect' ? S.sigma[k] : rate(k); }

  // ---------- drawing (red = warm / +B, blue = cold / −B, white = nothing)
  const tint = w => { const al = Math.min(1, Math.abs(w) * 1.6) ** 0.8, [r2, g2, b2] = w < 0 ? [31, 79, 224] : [212, 35, 26]; return [255 + (r2 - 255) * al, 255 + (g2 - 255) * al, 255 + (b2 - 255) * al]; };
  function paintImg(canvas, w, h, val, smooth) {
    const im = new ImageData(w, h), cv = document.createElement('canvas'); cv.width = w; cv.height = h;
    for (let j = 0; j < h; j++) for (let i = 0; i < w; i++) im.data.set([...tint(val(i, j)), 255], 4 * (i + j * w));
    cv.getContext('2d').putImageData(im, 0, 0); const g = canvas.getContext('2d'); g.imageSmoothingEnabled = smooth; g.clearRect(0, 0, canvas.width, canvas.height);
    g.drawImage(cv, 0, 0, canvas.width, canvas.height); return g; }
  function drawConv(cvs) {
    const top = Math.max(S.F.OPT.logA, S.F.CONV.logA), dpr = devicePixelRatio || 1, fld = {}; let mx = 1e-30;
    for (const k of ['OPT', 'CONV']) { fld[k] = convField(k, true); const sc = Math.exp(S.F[k].logA - top); fld[k].sc = sc; for (const v of fld[k].th) mx = Math.max(mx, Math.abs(v * sc)); }
    for (const k of ['OPT', 'CONV']) {
      const { th, ps, sc } = fld[k], { nx, nz } = S, c = cvs[k], nr = nz + 2;
      const g = paintImg(c, nx, nr, (i, j) => th[i + j * nx] * sc / mx, true);
      // flow arrows from ψ: u = ∂zψ, w = −∂xψ (periodic in x)
      const kx = c.width / nx, kz = c.height / (nr - 1); let um = 1e-30; const U = [];
      for (let j = 1; j <= nz; j++) for (let i = 0; i < nx; i += Math.max(1, Math.round(nx / 16))) {
        const u = (ps[i + (j + 1) * nx] - ps[i + (j - 1) * nx]) / (2 * S.hz), w = -(ps[(i + 1) % nx + j * nx] - ps[(i - 1 + nx) % nx + j * nx]) / (2 * S.hx);
        U.push([i, j, u, w]); um = Math.max(um, Math.hypot(u, w)); }
      g.strokeStyle = 'rgba(22,24,29,.75)'; g.lineWidth = 1.3 * dpr; const L = Math.min(kx * Math.max(1, Math.round(nx / 16)), kz) * 0.9;
      for (const [i, j, u, w] of U) { const a = Math.hypot(u, w) / um; if (a < 0.08) continue; const X = (i + 0.5) * kx, Z = j * kz, dx = u / um * L, dz = w / um * L;
        g.beginPath(); g.moveTo(X - dx / 2, Z - dz / 2); g.lineTo(X + dx / 2, Z + dz / 2); const an = Math.atan2(dz, dx), hd = 4 * dpr * Math.sqrt(a);
        g.lineTo(X + dx / 2 - hd * Math.cos(an - 0.5), Z + dz / 2 - hd * Math.sin(an - 0.5)); g.moveTo(X + dx / 2, Z + dz / 2); g.lineTo(X + dx / 2 - hd * Math.cos(an + 0.5), Z + dz / 2 - hd * Math.sin(an + 0.5)); g.stroke(); }
      g.fillStyle = '#d4231a'; g.fillRect(0, c.height - 3 * dpr, c.width, 3 * dpr); g.fillStyle = '#1f4fe0'; g.fillRect(0, 0, c.width, 3 * dpr);   // hot floor, cold lid
    }
  }
  function drawDyn(cvs) {
    let mx = 1e-30; for (const k of ['OPT', 'CONV']) for (const col of S.cols[k]) for (const v of col) mx = Math.max(mx, Math.abs(v));
    if (!S.quench) { mx = 1e-30; for (const k of ['OPT', 'CONV']) { const c = S.cols[k][S.cols[k].length - 1]; if (c) for (const v of c) mx = Math.max(mx, Math.abs(v)); } }
    for (const k of ['OPT', 'CONV']) {
      const cols = S.cols[k], n = 300, N = S.N, c = cvs[k];
      const g = paintImg(c, n, N + 2, (i, j) => { const col = cols[cols.length - n + i]; if (!col || j === 0 || j === N + 1) return 0;
        if (S.quench) return col[j - 1] / mx; let m = 1e-30; for (const v of col) m = Math.max(m, Math.abs(v)); return col[j - 1] / m; }, false);
      const dpr = devicePixelRatio || 1; g.setLineDash([4 * dpr, 4 * dpr]); g.strokeStyle = 'rgba(22,24,29,.5)'; g.beginPath(); g.moveTo(0, c.height / 2); g.lineTo(c.width, c.height / 2); g.stroke(); g.setLineDash([]);
      g.fillStyle = '#16181d'; g.font = `600 ${11 * dpr}px "Red Hat Text",sans-serif`; g.fillText(T('dy_north'), 6 * dpr, 13 * dpr); g.fillText(T('dy_eq'), 6 * dpr, c.height / 2 - 4 * dpr); g.fillText(T('dy_south'), 6 * dpr, c.height - 5 * dpr);
      g.textAlign = 'right'; g.fillText(T('dy_time'), c.width - 6 * dpr, c.height - 5 * dpr); g.textAlign = 'start';
    }
  }
  function plot(canvas) {
    const g = canvas.getContext('2d'), W = canvas.width, H = canvas.height, dpr = devicePixelRatio || 1;
    g.clearRect(0, 0, W, H); g.font = `${12 * dpr}px "Red Hat Text",sans-serif`;
    let lo = 1e9, hi = -1e9, t0 = 1e9, t1 = -1e9; for (const k in S.hist) for (const [t, l] of S.hist[k]) { lo = Math.min(lo, l); hi = Math.max(hi, l); t0 = Math.min(t0, t); t1 = Math.max(t1, t); }
    const left = 30 * dpr, bot = 22 * dpr, top = 28 * dpr;
    g.fillStyle = '#5b616b'; g.save(); g.translate(12 * dpr, (H + top - bot) / 2); g.rotate(-Math.PI / 2); g.textAlign = 'center'; g.fillText(T('dp_axis_y'), 0, 0); g.restore();
    g.textAlign = 'center'; g.fillText(T('dp_axis_t'), (W + left) / 2, H - 6 * dpr); g.textAlign = 'start';
    const s = k => { const v = sigmaOf(k); return Number.isFinite(v) ? (v >= 0 ? '+' : '') + v.toFixed(2) : '…'; };
    const ref = S.kind === 'convect' ? T('dp_exact') : T('dp_ref');
    const row = [[T('leg_opt_style'), '#16181d', 'OPT'], ['CONV', '#d4231a', 'CONV'], [ref, '#8a909a', 'REF']];
    let x = left; g.font = `600 ${12 * dpr}px "Red Hat Text",sans-serif`;
    for (const [lab, col, k] of row) { const txt = `${lab}: σ = ${s(k)}`; g.fillStyle = col; g.fillText(txt, x, 16 * dpr); x += g.measureText(txt).width + 18 * dpr; }
    if (!(hi > lo) || !(t1 > t0)) return;
    const pad = (hi - lo) * 0.08 + 0.05; lo -= pad; hi += pad;
    const X = t => left + (t - t0) / (t1 - t0) * (W - left - 10 * dpr), Y = l => H - bot - (l - lo) / (hi - lo) * (H - bot - top);
    for (const [, col, k] of [row[2], row[1], row[0]]) { g.strokeStyle = col; g.lineWidth = (k === 'REF' ? 1.4 : 2) * dpr; g.setLineDash(k === 'REF' ? [6 * dpr, 5 * dpr] : []);
      g.beginPath(); S.hist[k].forEach(([t, l], i) => i ? g.lineTo(X(t), Y(l)) : g.moveTo(X(t), Y(l))); g.stroke(); }
    g.setLineDash([]);
  }
  return {
    setup(kind, o) { if (kind === 'convect') convSetup(o.N, o.Ra); else dynSetup(o.N, o.Dn, o.quench); },
    step(nf) { if (S.kind === 'convect') convStep(nf); else dynStep(nf); },
    draw(cvs, paper) { if (S.kind === 'convect') drawConv(cvs); else drawDyn(cvs); plot(paper); },
    tap(fx, fz) {   // convection: a warm blob, added to every run in its own scale
      // the same kick in the real field for every run: each run stores (normalised shape) × e^{logA}
      const top = Math.max(...Object.keys(ORD).map(k => S.F[k].logA)), sc = k => S.quench ? 1 : Math.exp(top - S.F[k].logA);
      if (S.kind !== 'convect') { for (const k in ORD) { const f = S.F[k], a = (S.quench ? 0.3 : 1) * sc(k);
        for (let i = 0; i < f.N; i++) f.B[i] += a * Math.exp(-((((i + 1) * f.h - fz * Math.PI) / 0.2) ** 2)); } return; }
      const x0 = fx * S.W, z0 = fz, sg = 0.12;
      for (const k in ORD) { const f = S.F[k], a = 0.5 * sc(k); S.modes.forEach((md, i) => { const e = a * Math.exp(-(md.kx ** 2 + (md.m * Math.PI) ** 2) * sg * sg / 2) * Math.sin(md.m * Math.PI * z0);
        f.cr[i] += e * Math.cos(md.kx * x0); f.ci[i] -= e * Math.sin(md.kx * x0); }); renorm(f); }
    },
    aspect() { return S.kind === 'convect' ? S.D / S.W : 0.5; },
    sigma: sigmaOf, RA_C, get t() { return S.t; }, get kind() { return S.kind; },
  };
})();
