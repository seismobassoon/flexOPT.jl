# dev/forWenche — handoff memo for Wenche's Vp/Vs tomography

Claude-authored. No computation here yet: we wait for Wenche's answers (section 3 of the memo).

| file | what |
|---|---|
| `memo_zh-TW.md` | memo for Wenche (Traditional Chinese, Taiwan) |
| `memo_fr.md` | same memo in French, for Frédéric |
| `pairs_template.csv` | one line per measurement (fictitious values, format only) |
| `figures/` | workflow, waveform kernel → traveltime kernel (real, `k4` geometry: PREM, OPT3, T ≥ 50 s), voxels and rays |

Plan: kernels on the fly with `dev/spherical1DelasticKernel/lib`, integrated over the voxels; only `A`
(data × unknowns, Float32, unweighted) and `d` are stored, one HDF5 file per event. Full `AᵀC_d⁻¹A`
(with its off-diagonal terms) follows from `A`. If there are too many data, accumulate `AᵀC_d⁻¹A` instead.

To write once the answers are in: filter and source time function in the kernel weights, P on Z/R,
OPT5 kernels, voxel integration, HDF5 output.
