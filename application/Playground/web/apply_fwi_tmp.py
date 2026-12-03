"""Add the waveform-inversion game (and the hidden object for the tomography game) to the playground.
Run from application/Playground/web:  python3 apply_fwi_tmp.py   (expects fwi.js, fwi_ui_tmp.js, fwi_i18n_tmp.json next to it)"""
import json, os, re
def rep(t, a, b, name):
    assert t.count(a) == 1, f"{name}: found {t.count(a)}×"
    return t.replace(a, b)

# build_index.py: inline fwi.js and fwi_ui.js
p = "build_index.py"; t = open(p, encoding="utf-8").read()
if "/*FWI*/" not in t:
    a = 't = t.replace("/*TOMO*/", open(os.path.join(here, "tomo.js"), encoding="utf-8").read())\n'
    t = rep(t, a, a + 't = t.replace("/*FWI*/", open(os.path.join(here, "fwi.js"), encoding="utf-8").read())\n'
                     't = t.replace("/*FWIUI*/", open(os.path.join(here, "fwi_ui.js"), encoding="utf-8").read())\n', "build")
    open(p, "w", encoding="utf-8").write(t)

p = "template.html"; t = open(p, encoding="utf-8").read()
if "/*FWI*/" in t: raise SystemExit("template already has the FWI game")
t = rep(t, "/*TOMO*/\n", "/*TOMO*/\n/*FWI*/\n", "placeholder")
t = rep(t, "$('tUse').onclick = useField; $('tCopy').onclick = copyData;\n", "$('tUse').onclick = useField; $('tCopy').onclick = copyData;\n/*FWIUI*/\n", "ui placeholder")
# menu entry, right after the tomography game
m = re.search(r'<option value="tomo" data-i18n="eq_tomo">[^<]*</option>', t); assert m
t = t[:m.end()] + '<option value="fwi" data-i18n="eq_fwi">Find the hidden object (waveform inversion)</option>' + t[m.end():]
# hidden-object controls after the layout menu
a = '<option value="own" data-i18n="tl_own">My own (tap to place)</option></select></label>\n'
t = rep(t, a, a + '      <label class="f"><span data-i18n="o_obj">Hidden object</span><select id="tObj"><option value="none" data-i18n="o_none">None</option><option value="emoji" data-i18n="o_emoji">A random emoji</option><option value="letter" data-i18n="o_letter">A random letter</option><option value="random" data-i18n="o_random">Emoji or letter (surprise!)</option></select></label>\n'
                  '      <div class="rng"><span data-i18n="o_amp">Strength of the object (%)</span><output id="oOA"></output><input type="range" id="tOA" min="2" max="30" step="1" value="10"></div>\n', "obj ui")
# travel-time-only controls
for key in ["t_noise", "t_smooth", "t_cells"]:
    t = rep(t, f'<div class="rng"><span data-i18n="{key}">', f'<div class="rng ttonly"><span data-i18n="{key}">', key)
t = rep(t, '<div class="row"><button class="primary" id="tMeasure"', '<div class="row ttonly"><button class="primary" id="tMeasure"', "measure row")
t = rep(t, '<div class="row"><button id="tCopy"', '<div class="row ttonly"><button id="tCopy"', "copy row")
t = rep(t, '      <div class="row"><button id="tReveal"></button>',
        '      <div id="fwBox" hidden>\n'
        '        <div class="row"><button class="primary" id="fMeasure" data-i18n="f_measure">Make the seismograms</button><button class="primary" id="fGrad">Show the gradient</button></div>\n'
        '        <div class="row" style="margin-top:8px"><button class="primary" id="fStep" data-i18n="f_step">One step</button><button class="primary" id="fStep10" data-i18n="f_step10">10 steps</button></div>\n'
        '        <div class="row" style="margin-top:8px"><button id="fNew" data-i18n="f_new">New hidden object</button></div>\n'
        '      </div>\n'
        '      <div class="row"><button id="tReveal"></button>', "fw box")
t = rep(t, '  <p data-i18n="about_7"></p>\n', '  <p data-i18n="about_7"></p>\n  <p data-i18n="about_8"></p>\n', "about_8")
# state
t = rep(t, "units: 'm_ms', score: null };", "units: 'm_ms', score: null, kind: 'tt', objTT: 'none', objFWI: 'random', objAmp: 10, objName: '', base: null };", "TS")
# the hidden object goes into the truth; the given model is kept as the start of the inversion
t = rep(t, "  TS.g = { nx: smp.nx, nz: smp.nz, h: smp.h, s, mask, W: m.W, D: m.D };\n",
        "  TS.g = { nx: smp.nx, nz: smp.nz, h: smp.h, s, mask, W: m.W, D: m.D };\n"
        "  TS.base = s.slice(); TS.objName = ''; { const o = TS.kind === 'fwi' ? TS.objFWI : TS.objTT; if (o !== 'none') addObject(o); }\n", "tomoReset")
t = rep(t, "function tomoChanged(quiet) {\n", "function tomoChanged(quiet) {\n  fwReset();\n", "tomoChanged")
# drawing: right screen and the paper
t = rep(t, "  let Rx;\n  if (TS.res) {", "  let Rx;\n  if (TS.kind === 'fwi') Rx = fwiRight(put, gray, sky);\n  else if (TS.res) {", "tomoDraw right")
t = rep(t, "  tomoPlot();\n}\nfunction tomoMarks", "  if (TS.kind === 'fwi') fwiPlot(); else tomoPlot();\n}\nfunction tomoMarks", "tomoDraw plot")
# labels and info
a = "    $('tReveal').textContent = T(TS.reveal ? 't_hide' : 't_reveal'); $('tRays').textContent = T(TS.rays ? 't_norays' : 't_rays'); }"
t = rep(t, a, a[:-1] + "\n    const fw = TS.kind === 'fwi'; for (const el of document.querySelectorAll('.ttonly')) el.hidden = fw; $('fwBox').hidden = !fw; $('tRays').hidden = fw; if (fw) $('tPasteBox').hidden = true;\n"
        "    if (fw) { const gv = FW.view === 'grad' && FW.dir; $('capCn').textContent = T(gv ? 'f_cap_grad_n' : 'f_cap_model_n'); $('capC').textContent = gv ? T('f_cap_grad') : T('f_cap_model', { k: FW.st ? FW.st.k : 0 }); $('fGrad').textContent = T(FW.view === 'grad' ? 'f_model' : 'f_grad'); } }", "labels")
t = rep(t, "  if (st.eq === 'tomo') { $('info').textContent = T('info_tomo'); return; }", "  if (st.eq === 'tomo') { $('info').textContent = T(TS.kind === 'fwi' ? 'info_fwi' : 'info_tomo'); return; }", "info")
# menu: the game is the tomography screen with another kind
t = rep(t, "$('eq').onchange = e => { st.eq = e.target.value;",
        "$('eq').onchange = e => { fwCancel(); const val = e.target.value; TS.kind = val === 'fwi' ? 'fwi' : 'tt'; st.eq = val === 'fwi' ? 'tomo' : val; if (st.eq === 'tomo') syncObj();\n"
        "  if (TS.kind === 'fwi' && TS.field) { TS.field = false; selectModel(st.key); return; }", "eq onchange")
# say what was hidden
t = rep(t, "$('tReveal').onclick = () => { TS.reveal = !TS.reveal; labels(); tomoDraw(); };",
        "$('tReveal').onclick = () => { TS.reveal = !TS.reveal; labels(); tomoDraw(); if (TS.reveal && TS.objName) tMsg(T('f_was', { o: TS.objName })); };", "reveal")
open(p, "w", encoding="utf-8").write(t)

# texts
I = json.load(open("fwi_i18n_tmp.json", encoding="utf-8"))
en = list(json.load(open("i18n/en.json", encoding="utf-8")))
for c, add in I.items():
    q = f"i18n/{c}.json"; d = json.load(open(q, encoding="utf-8")); d.update(add)
    order = en + [k for k in add if k not in en]
    d = {k: d[k] for k in order if k in d}
    open(q, "w", encoding="utf-8").write(json.dumps(d, ensure_ascii=False, indent=1) + "\n")
print("ok")
