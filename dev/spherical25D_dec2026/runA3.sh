#!/bin/zsh
# Figure A, frequency part (22 Dec 2026): regular source, hat CMB/ICB coupling (bm = hat within 0.005 at every order,
# README; the bm LU costs 3-5x more per frequency), k ≤ 82 (25 mHz: G(ω) of τ = 30 s is 4e-3 there, the band is
# 2-20 mHz). Time part from runA2.sh (tag Gregbm). Serial, nice 19, one thread; figures outside iCloud (SPH25_OUT).
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d590_thrust30_OPT5_Q_f0.05_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=25 SPH25_TAU=30 SPH25_T0=90 SPH25_TMAX=2500 SPH25_SRCDEPTH=590 SPH25_PTSRC=regular SPH25_CORE=hat SPH25_KMAX=82
for M in 0 1 2; do SPH25_M=$M SPH25_VMODE=freqDSM nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/visco_vs_1D.jl; done
export SPH25_OUT=${SPH25_OUT:-/private/tmp/claude-502/s/754155852083/scratchpad/figs}
SPH25_ATAG=Gregbm SPH25_FTAG=Greg nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/compare3_mt.jl
SPH25_ATAG=Gregbm SPH25_FTAG=Greg nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/phase_windows.jl
