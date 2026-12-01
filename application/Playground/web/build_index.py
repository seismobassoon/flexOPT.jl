"""Rebuild web/index.html (the online Playground) from template.html + engine.js + data.

    python3 application/Playground/web/build_index.py

index.html is ONE self-contained file (~100 KB): the engine, the PREM coefficients (from
dataInput/model/earth/PREM.psv.model) and the two pictures are embedded, so it can be hosted
anywhere (claude.ai artifact, GitHub Pages, Dropbox, a USB key) and works offline on phones.
"""
import base64, json, os

here = os.path.dirname(os.path.abspath(__file__))
app = os.path.dirname(here)
root = os.path.dirname(os.path.dirname(app))

nums = []
with open(os.path.join(root, "dataInput", "model", "earth", "PREM.psv.model")) as f:
    for l in list(f)[1:]:
        l = l.strip()
        if not l or l.startswith("#"):
            continue
        try:
            nums.append([float(x) for x in l.split()])
        except ValueError:          # the final "end"
            pass
zones = []
for k in range(0, len(nums) - 5, 6):
    h = nums[k]
    avg = lambda a, b: [round((x + y) / 2, 4) for x, y in zip(a[:4], b[:4])]
    zones.append([h[0], h[1], avg(nums[k + 1], nums[k + 2]), avg(nums[k + 3], nums[k + 4])])

b64 = lambda p: base64.b64encode(open(p, "rb").read()).decode()
t = open(os.path.join(here, "template.html")).read()
t = t.replace("/*ENGINE*/", open(os.path.join(here, "engine.js")).read())
t = t.replace("/*PREM*/", json.dumps(zones, separators=(",", ":")))
t = t.replace("/*MARM*/", b64(os.path.join(app, "models", "marmousi_vp_1.5-5.5kms.png")))
t = t.replace("/*VOLC*/", b64(os.path.join(app, "pictures", "volcano_drawing.png")))
open(os.path.join(here, "index.html"), "w").write(t)
print("wrote", os.path.join(here, "index.html"), len(t), "bytes")
