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

* `helpers/anisotropicFreeSurface.jl`: free surface cut by the grid (ghosts σ·n = 0, band 5) for these media,
  elastic and viscoelastic, 2-D and 3-D, with the implicit march; `check_surface.jl`, `check_surface_march.jl`,
  `check_predictor.jl` test it (`surfaceCases.jl`: exact half-space solutions).
* `check_names.jl`: Hetero / Homo pairs.

## Entries (each one as `...Hetero` and `...Homo`)

Names follow the scheme of N. Fuji, 28 Dec 2026 (elastic / viscoelastic).

| | elastic, time | viscoelastic, time (L = 1, 2, 3) | frequency (complex c_IJ: viscoelastic) |
|---|---|---|---|
| 2-D P-SV | `2DelasticPSVTimeAniso` | `2DviscoelasticPSVTimeAnisoL2` | `2DelasticPSVFreqAniso` |
| 2.5-D, vector in x-z or along y | `2p5DelasticTimeAniso` | `2p5DviscoelasticTimeAnisoL2` | `2p5DelasticFreqAniso` |
| 2.5-D, any vector | `2p5DelasticTimeAnisoGeneral` | `2p5DviscoelasticTimeAnisoGeneralL2` | `2p5DelasticFreqAnisoGeneral` |
| 3-D | `3DelasticTimeAniso` | `3DviscoelasticTimeAnisoL2` | `3DelasticFreqAniso` |

## Example

    ch, _ = flexOPT.famousEquations("2DviscoelasticPSVTimeAnisoL2Hetero")
    rates = relaxationRates(2, fmin, fmax)                    # rad/s
    y = relaxationWeights(Q, rates, fmin, fmax)
    models = tiModels(ch.vars; A, C, F, L, N, axis=(sind(20), 0, cosd(20)), inertia=ρ,
        yields=[(A=y[l].*A, C=y[l].*C, F=y[l].*F, L=y[l].*L, N=y[l].*N) for l in 1:2], rates)

On the grid Δ = 1: moduli × (Δt/h)², rates × Δt, k × h. `axis` may also be an array of vectors.

## Free surface: how the viscoelastic case works

The memory equation is, at every node, w⁺ = α w + β (u⁺ + u). The memory forces are the stiffness of D^l, i.e. the
ELASTIC recipe with ρ = 0 and C = D^l: the viscoelastic march needs no other recipe and has the size of the elastic one.
Ghosts: the polynomial of each ghost satisfies (C - Σ β_l D^l):∇P·n = τ, where τ comes from the low-passed gradient of
the polynomial at the foot point (9 numbers per ghost and mechanism in 3-D).

## Results, 28 Dec 2026 (OPT3; medium A 9, C 6, F 1.8, L 1.6, N 2.6; relaxation of 5-9 % not proportional to C)

* Tilted plane, steady state, against exact solutions (3 incident waves + Rayleigh), G = points per S wavelength:
  2-D order 1.5-2.6 between G = 8, 16, 32 (axis at 50°: Rayleigh 36-40 %, 7-8 %, 1.4-1.8 %; vertical axis: 7-8 %, 2.5-2.8 %, 0.8-1.0 %);
  3-D generic axis: 6-19 % at G = 6, 1-3 % at G = 12. Complex frequency (-0.05i) to avoid the resonances of the box.
* March, exact Rayleigh wave during 4 periods: 2-D 28 % (G = 8), 5.3 % (G = 16); 3-D (G = 6) 15 % elastic, 18 % viscoelastic.
* Explicit march, 3-D tilted plane (550 free nodes), near27 + SPAI (band 2 or 3, patch 3³), 1 sweep, 2 corrections:
  0.3-0.4 % from the implicit one.
* Long runs, 1000 h/Vs, noise at every wavelength. Free disk R = 14: elastic +15 %, viscoelastic decays by 2000.
  Free ball R = 5, elastic: grows by about 3. Eigenvalues: growth 3e-3 Vs/h in TTI, 5e-3 in isotropic, all at ωh/Vs > 3
  (about 2 points per S wavelength or less); none below ωh/Vs = 0.8 (8 points). It comes from the cut rows + ghosts
  (operator asymmetric by 5 %), not from the anisotropy. Same ball, viscoelastic: decays from 41 to 9e-5.
* Isotropic limit: ghosts compared with those of src (see `check_surface.jl 2D`): equal to 2e-14.

## Not done

Anisotropic interfaces (Nitsche), fluid-solid, real 3-D topography (nodes grazed by the surface), variable medium with the
free surface, 2.5-D free surface, OPT5 with the free surface, mixed W, GPU. The large 3-D run is not done:
memory and time of the reduced operator are to be measured on the Rawil sub-box.
