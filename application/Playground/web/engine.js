// ---- engine: same schemes as application/Playground/core.jl (OPT predictor-corrector vs CONV) ----
const PAD = 30, MAXS = 40000;
const ricker = (t, f0, t0) => { const a = (Math.PI * f0 * (t - t0)) ** 2; return (1 - 2 * a) * Math.exp(-a); };
const EDGEFLAGS = { open: [1, 1, 1, 1], walls: [0, 0, 0, 0], freetop: [1, 1, 0, 1] }; // left right top bottom

function sampleModel(m, N) {
  const h = m.W / N, nx = N, nz = Math.max(10, Math.round(m.D / h)), v = new Float64Array(nx * nz);
  for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) {
    const i0 = Math.min(m.nx - 1, Math.floor((i + 0.5) * m.nx / nx)), j0 = Math.min(m.nz - 1, Math.floor((j + 0.5) * m.nz / nz));
    v[i + j * nx] = m.v[i0 + j0 * m.nx];
  }
  return { v, nx, nz, h };
}

function buildSim(m, N, eq, ppw, edges) {
  const { v, nx, nz, h } = sampleModel(m, N), NX = nx + 2 * PAD, NZ = nz + 2 * PAD, n = NX * NZ;
  const prop = new Float64Array(n), inside = new Uint8Array(n), damp = new Float64Array(n), op = EDGEFLAGS[edges];
  const a = 0.32 / PAD;
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NX; i++) {
    const k = i + j * NX, ii = Math.min(nx - 1, Math.max(0, i - PAD)), jj = Math.min(nz - 1, Math.max(0, j - PAD));
    const val = v[ii + jj * nx];
    let ok = 1;
    if (i < PAD) ok &= op[0]; if (i >= PAD + nx) ok &= op[1]; if (j < PAD) ok &= op[2]; if (j >= PAD + nz) ok &= op[3];
    if (i < 2 || j < 2 || i >= NX - 2 || j >= NZ - 2) ok = 0;
    ok = ok && Number.isFinite(val) && val > 0;
    inside[k] = ok ? 1 : 0; prop[k] = ok ? val : 0;
    const d = Math.max(0, PAD - i, i - (PAD + nx - 1), PAD - j, j - (PAD + nz - 1));
    damp[k] = Math.exp(-((a * d) ** 2));
  }
  const vmax = m.vhi; let vmin = Infinity; for (const x of v) if (x > 0 && x < vmin) vmin = x;
  const dt = eq === 'wave' ? 0.5 * h / vmax : 0.15 * h * h / vmax;
  const f0 = eq === 'wave' ? vmin / (2.5 * ppw * h) : 0;
  const F = () => ({ u: new Float64Array(n), uo: new Float64Array(n), un: new Float64Array(n), acc: new Float64Array(n), tmp: new Float64Array(n), tr: [] });
  return { eq, nx, nz, NX, NZ, h, dt, f0, t0: f0 ? 1.2 / f0 : 0, prop, inside, damp, vmax, src: [PAD + (nx >> 1), PAD + (nz >> 1)], recs: [], t: 0, it: 0, F: { OPT: F(), CONV: F() } };
}

const km2idx = (s, x, z) => [Math.min(s.nx - 1, Math.max(0, Math.floor(x / s.h))) + PAD, Math.min(s.nz - 1, Math.max(0, Math.floor(z / s.h))) + PAD];
function addReceiver(s, x, z) { s.recs.push(km2idx(s, x, z)); for (const k of ['OPT', 'CONV']) s.F[k].tr.push(new Array(Math.min(s.it, MAXS)).fill(0)); }
function clearReceivers(s) { s.recs = []; for (const k of ['OPT', 'CONV']) s.F[k].tr = []; }
function restart(s) { s.t = 0; s.it = 0; for (const k of ['OPT', 'CONV']) { const f = s.F[k]; for (const a of [f.u, f.uo, f.un, f.acc, f.tmp]) a.fill(0); f.tr = f.tr.map(() => []); } }
function addHeat(s, x, z, amp = 1, sig = 3) {
  const [ic, jc] = km2idx(s, x, z), R = Math.ceil(4 * sig);
  for (const k of ['OPT', 'CONV']) { const u = s.F[k].u;
    for (let j = Math.max(0, jc - R); j <= Math.min(s.NZ - 1, jc + R); j++) for (let i = Math.max(0, ic - R); i <= Math.min(s.NX - 1, ic + R); i++) {
      const q = i + j * s.NX; if (s.inside[q]) u[q] += amp * Math.exp(-((i - ic) ** 2 + (j - jc) ** 2) / (2 * sig * sig)); } }
}
function paint(s, x, z, val, rad) {
  const [ic, jc] = km2idx(s, x, z), v = Math.min(s.vmax, Math.max(1e-3 * s.vmax, val));
  for (let j = Math.max(PAD, jc - rad); j <= Math.min(PAD + s.nz - 1, jc + rad); j++)
    for (let i = Math.max(PAD, ic - rad); i <= Math.min(PAD + s.nx - 1, ic + rad); i++) {
      const q = i + j * s.NX; if ((i - ic) ** 2 + (j - jc) ** 2 <= rad * rad && s.inside[q]) s.prop[q] = v; }
}

function stepWave(s, f, opt) {
  const { NX, NZ, h, dt, prop: c, inside, damp } = s, ih2 = 1 / (h * h), { u, uo, un, acc, tmp } = f;
  for (let j = 1; j < NZ - 1; j++) for (let i = 1, k = j * NX + 1; i < NX - 1; i++, k++)
    acc[k] = inside[k] ? c[k] * c[k] * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX] - 4 * u[k]) * ih2 : 0;
  let a = acc;
  if (opt) {
    for (let j = 2; j < NZ - 2; j++) for (let i = 2, k = j * NX + 2; i < NX - 2; i++, k++) {
      if (!inside[k]) { tmp[k] = 0; continue; }
      const c2 = c[k] * c[k];
      const cr = u[k + NX + 1] + u[k + NX - 1] + u[k - NX + 1] + u[k - NX - 1] - 2 * (u[k + 1] + u[k - 1] + u[k + NX] + u[k - NX]) + 4 * u[k];
      const la = acc[k + 1] + acc[k - 1] + acc[k + NX] + acc[k - NX] - 4 * acc[k];
      tmp[k] = acc[k] + c2 / 6 * cr * ih2 - (h * h - c2 * dt * dt) / 12 * la * ih2;
    }
    a = tmp;
  }
  for (let k = 0; k < NX * NZ; k++) {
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

function step(s, n) {
  for (let m = 0; m < n; m++) {
    for (const k of ['OPT', 'CONV']) {
      const f = s.F[k];
      s.eq === 'wave' ? stepWave(s, f, k === 'OPT') : stepDiff(s, f, k === 'OPT');
      if (s.it < MAXS) s.recs.forEach((r, i) => f.tr[i].push(f.u[r[0] + r[1] * s.NX]));
    }
    s.t += s.dt; s.it++;
  }
}
