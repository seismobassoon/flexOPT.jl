#!/bin/zsh
# 30 Dec 2026 (coordinator's job after the m = 1 xzm crashes): short Jacobi trials of the mass solve, 150 s of march from
# the saved dx 12.5 iso PREM systems. m = 0: LU against Jacobi (tol 1e-12) at the same imposed λ, traces must agree to
# rounding; m = 1: Jacobi alone (the LU crashes there), residual must stay ≤ 1e-10.
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MallocDeferredReclaim=0 MallocSecureAllocator=0 MallocNanoZone=0
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d200_thrust30_OPT5h2.5_Q_f0.15_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=12.5 SPH25_TAU=7.5 SPH25_T0=30 SPH25_TMAX=150 SPH25_SRCDEPTH=200 SPH25_PTSRC=regular SPH25_CORE=bm
export SPH25_SLS_FMAX=0.05 SPH25_REF_FMAX=0.15 SPH25_ISO=1 SPH25_SEED=1 SPH25_ANOMALY= SPH25_STAGE=march SPH25_VMODE=time
B=_dx12.5_Gregbm_B5.0_L5_sf0.05_f0.15_tau7.5_T2500.0_iso_sys.jld2
run() { echo "=== $* start $(date)"; env "$@" nice -n 10 julia --project=. -t 1 --heap-size-hint=24G dev/spherical25D_dec2026/visco_vs_1D.jl; echo "=== $* end $(date) exit $?"; }
run SPH25_M=0 SPH25_SYSFILE=visco_time_mt989711_m0$B SPH25_LAMBDA=47.32 SPH25_MASS=lu
run SPH25_M=0 SPH25_SYSFILE=visco_time_mt989711_m0$B SPH25_LAMBDA=47.32 SPH25_MASS=jacobi SPH25_MASS_TOL=1e-12
run SPH25_M=1 SPH25_SYSFILE=visco_time_mt989711_m1$B SPH25_MASS=jacobi SPH25_MASS_TOL=1e-12
