#!/usr/bin/env python3
"""notebooks/giacOPT/jl2ipynb.py (Claude-authored, 18 Dec 2026)

Convert a percent-format Julia script ("# %%" code cells, "# %% [markdown]" cells with
"# " prefixes) into a Jupyter notebook for the julia-1.13 kernel. The .jl files are the
editable sources; the .ipynb files are executed with
    jupyter nbconvert --to notebook --execute --inplace <nb>.ipynb
so that their outputs are saved on disk.
"""
import json, sys, pathlib

def convert(src):
    lines = pathlib.Path(src).read_text().splitlines()
    cells, kind, buf = [], None, []
    def flush():
        if kind is None:
            return
        while buf and not buf[-1].strip():
            buf.pop()
        if kind == "markdown":
            text = [l[2:] if l.startswith("# ") else l.lstrip("#") for l in buf]
            cells.append({"cell_type": "markdown", "metadata": {},
                          "source": [t + "\n" for t in text[:-1]] + text[-1:]})
        else:
            cells.append({"cell_type": "code", "metadata": {}, "execution_count": None,
                          "outputs": [], "source": [t + "\n" for t in buf[:-1]] + buf[-1:]})
    for l in lines:
        if l.startswith("# %%"):
            flush()
            kind, buf = ("markdown" if "[markdown]" in l else "code"), []
        else:
            buf.append(l)
    flush()
    nb = {"cells": cells, "metadata": {
            "kernelspec": {"display_name": "Julia 1.13", "language": "julia", "name": "julia-1.13"},
            "language_info": {"name": "julia"}},
          "nbformat": 4, "nbformat_minor": 5}
    out = pathlib.Path(src).with_suffix(".ipynb")
    out.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n")
    print(out)

for f in sys.argv[1:]:
    convert(f)
