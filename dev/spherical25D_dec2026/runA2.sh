#!/bin/zsh
# Figure A redone once (22 Dec 2026): regular point source (exact M:∇w on the regular field) + Nitsche-OPT at the CMB and
# ICB by boundary moments (tag Gregbm); signed axis rows. Same processing and normalisation as runA.sh. Serial, nice 19,
# one thread (CMAME has the machine; keep < 30 GB).
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d590_thrust30_OPT5_Q_f0.05_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=25 SPH25_TAU=30 SPH25_T0=90 SPH25_TMAX=2500 SPH25_SRCDEPTH=590 SPH25_PTSRC=regular SPH25_CORE=bm
for M in 0 1 2; do SPH25_M=$M SPH25_VMODE=time nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/visco_vs_1D.jl; done
for M in 0 1 2; do SPH25_M=$M SPH25_VMODE=freqDSM nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/visco_vs_1D.jl; done
SPH25_ATAG=Gregbm nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/compare3_mt.jl
SPH25_ATAG=Gregbm nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/phase_windows.jl
