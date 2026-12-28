# dev/forWenche — Vp/Vs tomography kernels for Wenche (A computed on the Taiwan cluster)

Claude-authored for N. Fuji. Voxel-integrated finite-frequency kernels, traveltime and amplitude, dlnVp and
dlnVs, components Z, R, T, computed on the fly from SGT disks (`dev/spherical1DelasticKernel/lib`).
How to use it: `memo_zh-TW.md` (Wenche) or `memo_fr.md` (Frédéric), same content.

```
julia --project=. -t auto dev/forWenche/run.jl w0 --config=my_config.jl   # plan, sizes, solver matrices
julia --project=. -t auto dev/forWenche/run.jl w1 --config=my_config.jl   # SGTs   (--job=n: one disk)
julia --project=. -t auto dev/forWenche/run.jl w2 --config=my_config.jl   # A      (--job=n: one event)
julia --project=. -t auto dev/forWenche/run.jl w3                         # test against brute force
julia --project=. -t auto dev/forWenche/invert_and_filter.jl invert|filter|spike|matrix OUTDIR --out=file.h5
```

| file | what |
|---|---|
| `config_example.jl` | every choice (filter, model, operator, voxels); copy and edit |
| `pairs_template.csv` | one line per measurement (fictitious values, format only) |
| `lib/wencheKernels.jl` | filter and source time function, measurement weights, voxels, SGT store, rows of A |
| `stages/` | w0 plan, w1 SGTs, w2 A, w3 test (`config_test.jl`) |
| `slurm/submit.sh` | job arrays (not tried on a real cluster) |
| `invert_and_filter.jl` | LSQR inversion (A memory-mapped, it may exceed the memory), tomographic filtering R·m, spike tests, explicit R for small grids |
| `figures/` | figures of the memos |

The A files are written by JLD2, which writes HDF5; they were also read with h5py.
The SGTs do not contain the filter: only their highest frequency depends on it.
