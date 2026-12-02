"""Add a link to Goos, Fuji et al. (2026) in the neutrino mode of the playground.
Run from application/Playground/web:  python3 add_goos_ref.py <file>
  <file> = template.html (source) or index.html (built page, for testing).
Also adds the 'n_ref' text to every i18n/*.json when given template.html."""
import json, os, re, sys
URL = "https://arxiv.org/abs/2512.05840"
REF = {"en": "Learn more in our study:", "fr": "Pour aller plus loin, notre étude :", "ja": "詳しくは私たちの論文で：",
       "de": "Mehr dazu in unserer Studie:", "es": "Más en nuestro estudio:", "it": "Per saperne di più, il nostro studio:",
       "pt": "Saiba mais no nosso estudo:", "no": "Les mer i studien vår:", "ru": "Подробнее — в нашей статье:", "zh": "详见我们的论文："}
HTML = ('      <p class="msg"><span data-i18n="n_ref">Learn more in our study:</span> '
        f'<a href="{URL}" target="_blank" rel="noopener">Goos, Fuji et al. (2026), <i>Earth and Planetary Science Letters</i></a></p>\n')
p = sys.argv[1]; t = open(p, encoding="utf-8").read()
anchor = '      <p class="msg" data-i18n="n_help"></p>\n'
if 'data-i18n="n_ref"' not in t:
    assert t.count(anchor) == 1, "n_help paragraph not found"
    t = t.replace(anchor, anchor + HTML)
if p.endswith("index.html"):          # built page: add the key to the embedded I18N
    m = re.search(r"const I18N = (\{.*?\});\n", t)
    d = json.loads(m.group(1).replace("<\\/", "</"))
    for c in d: d[c]["n_ref"] = REF.get(c, REF["en"])
    t = t[:m.start(1)] + json.dumps(d, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/") + t[m.end(1):]
else:                                             # sources: add the key to each language file, after n_help
    for f in sorted(os.listdir("i18n")):
        if not f.endswith(".json"): continue
        q = os.path.join("i18n", f); d = json.load(open(q, encoding="utf-8")); c = f[:-5]
        out = {}
        for k, v in d.items():
            out[k] = v
            if k == "n_help": out["n_ref"] = REF.get(c, REF["en"])
        out.setdefault("n_ref", REF.get(c, REF["en"]))
        open(q, "w", encoding="utf-8").write(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
open(p, "w", encoding="utf-8").write(t); print("patched", p)
