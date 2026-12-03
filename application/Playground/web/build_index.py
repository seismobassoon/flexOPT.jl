"""Rebuild web/index.html (the online Playground) from template.html + engine.js + data.

    python3 application/Playground/web/build_index.py

index.html is ONE self-contained file (~150 KB): the engine, the Earth, Moon and Mars models (from
dataInput/model/), the two pictures and every language file in i18n/ are
embedded, so it can be hosted anywhere (GitHub Pages, Dropbox, a USB key) and works offline.
A language file that is not valid JSON, or that misses keys, is reported here (missing keys
fall back to English in the page).
"""
import base64, json, os

here = os.path.dirname(os.path.abspath(__file__))
app = os.path.dirname(here)
root = os.path.dirname(os.path.dirname(app))

def read_dsm(path):
    """DSM .psv.model: per zone 6 lines (rmin rmax rho0..3 / Vpv / Vph / Vsv / Vsh / eta Q);
    cubic polynomials in r / R, R = outer radius. A first line with a single number (nzone),
    comments (#) and the final "end" are skipped."""
    nums = []
    for l in open(path):
        l = l.strip()
        if not l or l.startswith("#"):
            continue
        try:
            nums.append([float(x) for x in l.split()])
        except ValueError:
            pass
    if nums and len(nums[0]) == 1:
        nums = nums[1:]
    zones = []
    avg = lambda a, b: [round((x + y) / 2, 5) for x, y in zip(a[:4], b[:4])]
    for k in range(0, len(nums) - 5, 6):
        h = nums[k]
        zones.append([h[0], h[1], avg(nums[k + 1], nums[k + 2]), avg(nums[k + 3], nums[k + 4]), [round(x, 5) for x in h[2:6]]])   # + density
    return zones


mdir = os.path.join(root, "dataInput", "model")
planets = {"earth": read_dsm(os.path.join(mdir, "earth", "PREM.psv.model")),       # Dziewonski & Anderson 1981
           "moon": read_dsm(os.path.join(mdir, "moon", "vprem.psv.model")),         # VPREMOON, Garcia et al. 2011
           "mars": read_dsm(os.path.join(mdir, "mars", "TAYAKr.psv.model"))}        # TAYAK, Khan et al. 2016
for k, z in planets.items():
    print(f"  {k}: {len(z)} zones, radius {z[-1][1]} km")

# languages: i18n/<code>.json, English first
langs = {}
idir = os.path.join(here, "i18n")
en = json.load(open(os.path.join(idir, "en.json"), encoding="utf-8"))
for f in sorted(os.listdir(idir)):
    if not f.endswith(".json"):
        continue
    code = f[:-5]
    try:
        d = json.load(open(os.path.join(idir, f), encoding="utf-8"))
    except ValueError as e:
        raise SystemExit(f"i18n/{f} is not valid JSON: {e}")
    missing = [k for k in en if k not in d and not k.startswith("_")]
    extra = [k for k in d if k not in en]
    for k, v in d.items():
        if k in en and not k.startswith("_"):
            want = sorted(set(__import__("re").findall(r"\{(\w+)\}", en[k])))
            got = sorted(set(__import__("re").findall(r"\{(\w+)\}", str(v))))
            if want != got:
                print(f"  ! {f}: '{k}' should keep the placeholders {want}, has {got}")
    if missing:
        print(f"  {f}: {len(missing)} untranslated (English is shown): {', '.join(missing[:8])}{' ...' if len(missing) > 8 else ''}")
    if extra:
        print(f"  {f}: unknown keys ignored: {', '.join(extra)}")
    langs[code] = d
langs = dict(sorted(langs.items(), key=lambda kv: (kv[0] != "en", kv[0])))
print("languages:", ", ".join(f"{c} ({d.get('_name', c)})" for c, d in langs.items()))

b64 = lambda p: base64.b64encode(open(p, "rb").read()).decode()
t = open(os.path.join(here, "template.html"), encoding="utf-8").read()
t = t.replace("/*ENGINE*/", open(os.path.join(here, "engine.js"), encoding="utf-8").read())
t = t.replace("/*TOMO*/", open(os.path.join(here, "tomo.js"), encoding="utf-8").read())
t = t.replace("/*FWI*/", open(os.path.join(here, "fwi.js"), encoding="utf-8").read())
t = t.replace("/*FWIUI*/", open(os.path.join(here, "fwi_ui.js"), encoding="utf-8").read())
t = t.replace("/*EARTH1D*/", open(os.path.join(here, "earth1d.js"), encoding="utf-8").read())
t = t.replace("/*DEEP*/", open(os.path.join(here, "deep.js"), encoding="utf-8").read())
t = t.replace("/*PLANETS*/", json.dumps(planets, separators=(",", ":")))
t = t.replace("/*MARM*/", b64(os.path.join(app, "models", "marmousi_vp_1.5-5.5kms.png")))
t = t.replace("/*I18N*/", json.dumps(langs, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
open(os.path.join(here, "index.html"), "w", encoding="utf-8").write(t)
print("wrote", os.path.join(here, "index.html"), len(t), "bytes")
