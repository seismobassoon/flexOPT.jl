# tiWaves_dec2026: transverse isotropy, elastic and viscoelastic, 2-D / 2.5-D / 3-D

Written by Claude for Nobu, 25 Dec 2026, on main 86db0dc. `src/` is touched by one file only:
`src/motorsOPT/famousEquations.jl` (entries appended at the end, nothing existing is changed).

* `helpers/transverseIsotropy.jl`: (A, C, F, L, N) + symmetry vector -> arrays in the order of `vars`;
  relaxation rates and weights for a constant Q.
* `check_freq.jl`: plane waves of the exact medium in the assembled operator.
* `check_hetero.jl`: manufactured solution, variable medium and turning symmetry vector; isotropic limit.
* `check_time.jl`: 2-D time march against an exact-in-space reference.
* `check_visco_residual.jl`: residual of every time-domain entry.
* `memoryMarch.jl`: explicit march with the memory variables eliminated.

## Entries

| | elastic, time | viscoelastic, time (L = 1, 2, 3) | frequency (complex c_IJ: viscoelastic) |
|---|---|---|---|
| 2-D P-SV | `2DsismoTimeAnisoHetero` | `2DsismoTimeAnisoViscoL2Hetero` | `2DsismoFreqAnisoHetero` |
| 2.5-D, vector in x-z or along y | `2p5DsismoTimeAnisoHetero` | `2p5DsismoTimeAnisoViscoL2Hetero` | `2p5DsismoFreqAnisoHetero` |
| 2.5-D, any vector | `2p5DsismoTimeAnisoGeneralHetero` | `2p5DsismoTimeAnisoGeneralViscoL2Hetero` | `2p5DsismoFreqAnisoGeneralHetero` |
| 3-D | `3DsismoTimeAnisoHetero` (exists) | `3DsismoTimeAnisoViscoL2Hetero` | `3DsismoFreqAnisoHetero` |

## Example

    ch, _ = flexOPT.famousEquations("2DsismoTimeAnisoViscoL2Hetero")
    rates = relaxationRates(2, fmin, fmax)                    # rad/s
    y = relaxationWeights(Q, rates, fmin, fmax)
    models = tiModels(ch.vars; A, C, F, L, N, axis=(sind(20), 0, cosd(20)), inertia=ρ,
        yields=[(A=y[l].*A, C=y[l].*C, F=y[l].*F, L=y[l].*L, N=y[l].*N) for l in 1:2], rates)

On the grid Δ = 1: moduli × (Δt/h)², rates × Δt, k × h. `axis` may also be an array of vectors.

## Not done

Cut cells, free surface, fluid-solid interfaces, OPT5 beyond the 2-D frequency case, mixed W,
2.5-D and 3-D marches (only the residual of their rows is checked), GPU.
