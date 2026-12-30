#!/bin/zsh
# 30 Dec 2026 (N. Fuji, card "dx 12,5 km, isotrope, ~8 h"): PREM against Paul's sb11 (G1m20_sb11_03140) in 2.5-D,
# both Voigt-isotropic (SPH25_ISO=1: TI path fed with κ, μ, Q kept), m = 0 and 1, dx 12.5 km, figure B source (30° thrust
# at 200 km, regular point source), Nitsche-OPT at CMB/ICB, τ 7.5 s, SLS to 0.05 Hz (band 2–20 mHz), 2500 s.
# Build and march in two processes (SPH25_STAGE), allocator settings of runB_prem_stages.sh; a failed stage is retried
# once (the macOS libmalloc crash; the guard kills a julia child stuck at 0 % CPU, which then exits 137).
# SPH25_JULIA (30 Dec 2026): julia command, e.g. "julia +1.13 --project=$HOME/Documents/Github/flexOPT-julia113" (src still read from this checkout)
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MallocDeferredReclaim=0 MallocSecureAllocator=0 MallocNanoZone=0
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d200_thrust30_OPT5h2.5_Q_f0.15_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=12.5 SPH25_TAU=7.5 SPH25_T0=30 SPH25_TMAX=2500 SPH25_SRCDEPTH=200 SPH25_PTSRC=regular SPH25_CORE=bm
export SPH25_SLS_FMAX=0.05 SPH25_REF_FMAX=0.15 SPH25_ISO=1 SPH25_SEED=1
for AN in ${=SB11_MODELS:-PREM G1m20_sb11_03140}; do
  [ $AN = PREM ] && export SPH25_ANOMALY= || export SPH25_ANOMALY=$AN
  for M in ${=SPH25_MS:-0 1}; do for ST in ${=SPH25_STAGES:-build march}; do
    for TRY in 1 2; do
      echo "=== $AN m=$M $ST try $TRY start $(date)"
      SPH25_STAGE=$ST SPH25_M=$M SPH25_VMODE=time nice -n 10 ${=SPH25_JULIA:-julia --project=.} -t 1 --heap-size-hint=${SPH25_HEAPHINT:-24G} dev/spherical25D_dec2026/visco_vs_1D.jl
      rc=$?; echo "=== $AN m=$M $ST try $TRY end $(date) exit $rc"; [ $rc = 0 ] && break
    done
    [ $rc = 0 ] || exit $rc
  done; done
done
