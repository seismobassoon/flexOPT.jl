#!/bin/zsh
# Figure A (N. Fuji 19:15Z): PREM + Q, τ 30 s, dx 25 km, 30° thrust at 590 km (point source through Γ_M), m = 0, 1, 2,
# stations every 5° on φ = 30°, three components. Serial, nice 19, one thread (CMAME runs at night).
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d590_thrust30_OPT5_Q_f0.05_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=25 SPH25_TAU=30 SPH25_T0=90 SPH25_TMAX=2500 SPH25_SRCDEPTH=590
for M in 0 1 2; do
  SPH25_M=$M SPH25_VMODE=time nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/visco_vs_1D.jl
done
for M in 0 1 2; do
  SPH25_M=$M SPH25_VMODE=freqDSM nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/visco_vs_1D.jl
done
nice -n 19 julia --project=. -t 1 dev/spherical25D_dec2026/compare3_mt.jl
