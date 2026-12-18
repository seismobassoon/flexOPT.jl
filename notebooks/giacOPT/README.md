# notebooks/giacOPT — GiacOPT (dev/giacOPT) reproduces known schemes

Claude-authored (18 Dec 2026). The `.ipynb` files are generated from the percent-format
`.jl` sources and executed, so their saved outputs are the results:

```sh
cd notebooks/giacOPT
python3 jl2ipynb.py 0*.jl
for nb in 0*.ipynb; do jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.kernel_name=julia-1.13 "$nb"; done
```

The notebooks activate `dev/giacOPT` (Giac.jl, CairoMakie) through `nbsetup.jl`; the
`.jl` sources also run as plain scripts (`julia 01_FDM_from_Dirac.jl`).
Contents and results: see dev/giacOPT/README.md.
