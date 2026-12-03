// ---- hidden object (emoji or letter) and the waveform-inversion game (uses TS, the tomography layout and FWI)
const EMOJI = ['🐟', '🐙', '🦖', '⭐', '❤️', '🍄', '🐱', '🚀', '🎵', '🌋', '🐳', '🍎', '☂️', '🎸', '👻', '🦀', '🐌', '🌙'];
function addObject(kind) {
  const g = TS.g, { nx, nz } = g, n = nx * nz;
  let useEmoji = kind === 'emoji' || (kind === 'random' && Math.random() < 0.5);
  const cv = document.createElement('canvas'); cv.width = nx; cv.height = nz; const x = cv.getContext('2d', { willReadFrequently: true });
  for (let tries = 0; tries < 40; tries++) {
    if (tries === 20) useEmoji = false;                                  // no emoji font: a letter instead
    const txt = useEmoji ? EMOJI[Math.random() * EMOJI.length | 0] : String.fromCharCode(65 + (Math.random() * 26 | 0));
    const size = Math.round(Math.min(nx, nz) * (0.38 + 0.2 * Math.random()));
    x.clearRect(0, 0, nx, nz); x.font = `${useEmoji ? '' : '900 '}${size}px "Red Hat Display",sans-serif`; x.textAlign = 'center'; x.textBaseline = 'middle'; x.fillStyle = '#000';
    x.fillText(txt, nx * (0.3 + 0.4 * Math.random()), nz * (0.4 + 0.3 * Math.random()));
    const a = x.getImageData(0, 0, nx, nz).data; let tot = 0, inside = 0; const w = new Float32Array(n);
    for (let k = 0; k < n; k++) { const al = a[4 * k + 3] / 255; w[k] = al; tot += al; if (g.mask[k]) inside += al; }
    if (tot < 0.01 * n || inside < 0.97 * tot) continue;
    const amp = (Math.random() < 0.65 ? 1 : -1) * TS.objAmp / 100;
    for (let k = 0; k < n; k++) if (g.mask[k] && w[k] > 0.01) g.s[k] = 1 / ((1 / g.s[k]) * (1 + amp * w[k]));
    TS.objName = txt; return;
  }
}
function syncObj() {
  const fwi = TS.kind === 'fwi', none = $('tObj').querySelector('option[value="none"]'); none.hidden = fwi; none.disabled = fwi;   // (iOS ignores hidden options)
  $('tObj').value = fwi ? TS.objFWI : TS.objTT;
}

const FW = { S: null, obs: null, st: null, view: 'model', dir: null, job: 0, busy: false, anim: null, animMax: 0, syn0: null, hist: [], map: null, mapP: null };
function fwCancel() { FW.job++; FW.busy = false; FW.anim = null; fwButtons(); }
function fwReset() { fwCancel(); Object.assign(FW, { S: null, obs: null, st: null, view: 'model', dir: null, syn0: null, hist: [] }); }
function fwButtons() { for (const id of ['fMeasure', 'fGrad', 'fStep', 'fStep10']) { const b = $(id); if (b) b.disabled = FW.busy; } }
function fwJob(gen, onStep, onDone) {
  const id = ++FW.job; FW.busy = true; fwButtons();
  const tick = () => {
    if (id !== FW.job) return;
    const t0 = performance.now(); let r;
    try { do { r = gen.next(); } while (!r.done && !(r.value && r.value.u) && performance.now() - t0 < 25); }   // a wave frame: show it now
    catch (e) { FW.busy = false; fwButtons(); tMsg(String(e.message || e), true); return; }
    if (r.done) { FW.busy = false; fwButtons(); onDone(r.value); return; }
    try { if (onStep) onStep(r.value); } catch (e) { console.error(e); }   // a drawing problem must not stop the computation
    requestAnimationFrame(tick);
  };
  requestAnimationFrame(tick);
}
// the inversion grid (coarser than the drawing grid) and where shots/receivers fall on it
function fwBuild() {
  const g = TS.g, nxf = 56, hf = g.W / nxf, nzf = Math.max(8, Math.round(g.D / hf)), nin = nxf * nzf;
  const mask = new Uint8Array(nin), vt = new Float64Array(nin), vs = new Float64Array(nin);
  const fine = (i, j) => Math.min(g.nx - 1, Math.floor((i + 0.5) * hf / g.h)) + Math.min(g.nz - 1, Math.floor((j + 0.5) * hf / g.h)) * g.nx;
  for (let j = 0; j < nzf; j++) for (let i = 0; i < nxf; i++) { const k = fine(i, j), q = i + j * nxf; mask[q] = g.mask[k]; vt[q] = mask[q] ? 1 / g.s[k] : NaN; vs[q] = mask[q] ? 1 / TS.base[k] : NaN; }
  const snap = ([x, z]) => { const i0 = Math.min(nxf - 1, Math.floor(x / hf)), j0 = Math.min(nzf - 1, Math.floor(z / hf));
    for (let r = 0; r <= 3; r++) for (let j = j0 - r; j <= j0 + r; j++) for (let i = i0 - r; i <= i0 + r; i++) if (i >= 0 && j >= 0 && i < nxf && j < nzf && mask[i + j * nxf]) return [i, j];
    return null; };
  const uniq = a => { const seen = new Set(); return a.filter(p => p && !seen.has(p + '') && seen.add(p + '')); };
  const shots = uniq(TS.shots.map(snap)), geos = uniq(TS.geos.map(snap));
  FW.S = FWI.setup({ nx: nxf, nz: nzf, h: hf, vtrue: vt, vstart: vs, mask, shots, geos, ppw: 10 });
  FW.vtrue = vt; FW.vstart = vs;
  FW.map = new Int32Array(g.nx * g.nz); FW.mapP = new Int32Array(g.nx * g.nz);
  for (let j = 0; j < g.nz; j++) for (let i = 0; i < g.nx; i++) { const I = Math.min(nxf - 1, Math.floor((i + 0.5) * g.h / hf)), J = Math.min(nzf - 1, Math.floor((j + 0.5) * g.h / hf));
    FW.map[i + j * g.nx] = I + J * nxf; FW.mapP[i + j * g.nx] = FW.S.pk(I, J); }
}
const fwPct = v => Math.round(100 * Math.min(1, (v.shot + (v.n != null ? v.n / FW.S.nt : (v.part || 0) * 0.5)) / FW.S.shots.length));
function fwMeasure() {
  if (TS.shots.length < 1 || TS.geos.length < 1) { tMsg(T('t_need_geo'), true); return; }
  fwReset(); fwBuild(); labels();
  fwJob(FWI.observe(FW.S, FW.vtrue, true),
    v => { if (v.u) { FW.anim = v.u; tomoDraw(); } tMsg(T('f_running', { p: fwPct(v) })); },
    obs => { FW.obs = obs; FW.anim = null; FW.st = { v: FW.vstart.slice(), eps: 0.03, k: 0, J0: null }; FW.hist = [];
      tMsg(T('f_measured', { s: FW.S.shots.length, g: FW.S.geos.length })); labels(); tomoDraw(); });
}
function fwHaveGrad(G) { const st = FW.st; st.grad = G; st.J = G.J; if (st.J0 == null) st.J0 = G.J; FW.syn0 = G.syn0; FW.hist.push(100 * st.J / st.J0); FW.dir = FWI.direction(FW.S, G); }
function fwGrad() {
  if (!FW.obs) { tMsg(T('f_need'), true); return; }
  if (FW.view === 'grad') { FW.view = 'model'; labels(); tomoDraw(); return; }
  const show = () => { FW.view = 'grad'; labels(); tomoDraw(); tMsg(T('f_grad_done')); };
  if (FW.dir) { show(); return; }
  fwJob(FWI.gradient(FW.S, FW.st.v, FW.obs), v => tMsg(T('f_running', { p: fwPct(v) })), G => { fwHaveGrad(G); show(); });
}
function fwSteps(n) {
  if (!FW.obs) { tMsg(T('f_need'), true); return; }
  const gen = (function* () {
    if (!FW.st.grad) { fwHaveGrad(yield* FWI.gradient(FW.S, FW.st.v, FW.obs)); }
    for (let i = 0; i < n; i++) { yield* FWI.step(FW.S, FW.st, FW.obs); fwHaveGrad(yield* FWI.gradient(FW.S, FW.st.v, FW.obs)); yield { done1: true }; }
  })();
  const after = () => { labels(); tomoDraw(); tMsg(T('f_step_done', { k: FW.st.k, p: (100 * FW.st.J / FW.st.J0).toPrecision(2) })); };
  fwJob(gen, v => { if (v && v.done1) after(); else tMsg(T('f_stepping', { k: FW.st.k + 1 })); }, after);
}
const fwTint = (base, w) => { const al = Math.min(1, Math.abs(w) * 1.4) ** 0.8, c = w > 0 ? [212, 35, 26] : [31, 79, 224]; return base.map((b, i) => b + (c[i] - b) * al); };
function fwiRight(put, gray, sky) {
  const g = TS.g;
  if (FW.anim) { const u = FW.anim; let mx = 0; for (let k = 0; k < g.nx * g.nz; k++) if (g.mask[k]) mx = Math.max(mx, Math.abs(u[FW.mapP[k]]));
    FW.animMax = Math.max(mx, 0.97 * FW.animMax); const G = FW.animMax || 1e-30;
    return put(cvs.CONV, k => g.mask[k] ? fwTint([246, 246, 242], u[FW.mapP[k]] / G * 1.5) : sky); }
  if (FW.view === 'grad' && FW.dir) return put(cvs.CONV, k => g.mask[k] ? fwTint([250, 250, 248], FW.dir[FW.map[k]]) : sky);
  if (FW.st) return put(cvs.CONV, k => { if (!g.mask[k]) return sky; const v = FW.st.v[FW.map[k]]; return gray(Number.isFinite(v) ? v : 1 / TS.base[k]); });   // edge cells outside the coarse grid
  return put(cvs.CONV, k => g.mask[k] ? gray(1 / TS.base[k]) : sky);
}
function fwiPlot() {
  const c = $('seis'), g = c.getContext('2d'), W = c.width, H = c.height, dpr = devicePixelRatio || 1;
  g.clearRect(0, 0, W, H); g.font = `${12 * dpr}px "Red Hat Text",sans-serif`; g.fillStyle = '#5b616b';
  if (!FW.obs) { g.fillText(T('f_plot_empty'), 14 * dpr, 24 * dpr); return; }
  const S = FW.S, nt = S.nt, nr = S.geos.length, obs = FW.obs[0], syn = FW.syn0;
  const left = 46 * dpr, right = W * 0.74, top = 10 * dpr, bot = 24 * dpr, sp = (right - left) / nr;
  const X = i => left + (i + 0.5) * sp, Y = n => top + n / nt * (H - top - bot);
  let mx = 0; for (const v of obs) mx = Math.max(mx, Math.abs(v)); mx = mx || 1;
  g.textAlign = 'center'; g.fillText(T('t_axis_idx'), (left + right) / 2, H - 5 * dpr);
  g.save(); g.translate(12 * dpr, H / 2); g.rotate(-Math.PI / 2); g.fillText(T('t_axis_t', { u: 's' }), 0, 0); g.restore();
  g.textAlign = 'right'; for (let k = 0; k <= 4; k++) { const n = nt * k / 4; g.fillText(+(n * S.dt).toPrecision(2), left - 4 * dpr, Y(n) + 4 * dpr); }
  const tr = (arr, col) => { g.strokeStyle = col; g.lineWidth = 1 * dpr;
    for (let i = 0; i < nr; i++) { g.beginPath(); for (let n = 0; n < nt; n += 2) { const x = X(i) + Math.max(-1.3, Math.min(1.3, 2.5 * arr[i * nt + n] / mx)) * sp; n ? g.lineTo(x, Y(n)) : g.moveTo(x, Y(n)); } g.stroke(); } };
  tr(obs, '#16181d'); if (syn) tr(syn, '#d4231a');
  // misfit history (in % of the start)
  const L = W * 0.79, R = W - 12 * dpr, Tp = top + 16 * dpr, B = H - bot, h = FW.hist;
  g.strokeStyle = '#c9ccd2'; g.lineWidth = 1 * dpr; g.strokeRect(L, Tp, R - L, B - Tp);
  g.fillStyle = '#5b616b'; g.textAlign = 'start'; g.fillText(T('f_misfit'), L, top + 8 * dpr);
  if (h.length) { g.strokeStyle = '#d4231a'; g.lineWidth = 1.6 * dpr; g.beginPath();
    h.forEach((p, i) => { const x = L + (h.length > 1 ? i / (h.length - 1) : 0.5) * (R - L), y = B - Math.min(100, p) / 100 * (B - Tp); i ? g.lineTo(x, y) : g.moveTo(x, y); }); g.stroke();
    g.fillStyle = '#d4231a'; g.textAlign = 'right'; g.fillText(h[h.length - 1].toPrecision(2) + ' %', R - 3 * dpr, Tp + 13 * dpr); }
}
$('fMeasure').onclick = fwMeasure; $('fGrad').onclick = fwGrad; $('fStep').onclick = () => fwSteps(1); $('fStep10').onclick = () => fwSteps(10);
$('fNew').onclick = () => { tomoReset(); labels(); info(); };
$('tObj').onchange = e => { if (TS.kind === 'fwi') TS.objFWI = e.target.value; else TS.objTT = e.target.value; tomoReset(); labels(); };
$('tOA').oninput = e => { TS.objAmp = +e.target.value; $('oOA').textContent = e.target.value; }; $('tOA').onchange = () => { tomoReset(); labels(); }; $('oOA').textContent = $('tOA').value;
