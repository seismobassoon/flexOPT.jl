#!/bin/zsh
# 12.5 s run (prepared 20 Dec 2026, launch only after the CMAME timings): 1-D references to 0.15 Hz, then the 2.5-D
# viscoelastic march at dx 6.25 km (OPT5, ghosts band 5), SLS on 1–150 mHz with 7 mechanisms, source τ 12.5 s, t0 40 s.
cd "$(dirname $0)/../.."
export SPH25_REF_FMAX=0.15 SPH25_SLS_FMAX=0.15 SPH25_NSLS=7 SPH25_DX=6.25 SPH25_TAU=12.5 SPH25_T0=40 SPH25_TMAX=2500
SPH25_1DKEY=DSMconv_ref julia --project=. dev/spherical25D_dec2026/ref1D_fzQ.jl
SPH25_1DKEY=OPT5 julia --project=. dev/spherical25D_dec2026/ref1D_fzQ.jl
SPH25_MASS=${SPH25_MASS:-lu} SPH25_VMODE=time julia --project=. -t 4 dev/spherical25D_dec2026/visco_vs_1D.jl
SPH25_BW_F2=80e-3 julia --project=. dev/spherical25D_dec2026/compare3_visco_vel.jl
