#!/bin/zsh
# 29 Dec 2026: m = 2 in two processes, SPH25_STAGE=build (system saved to <tag>_sys.jld2) then march, with the second
# allocator setting (m = 2 died three times in libmalloc xzm reclaim in one process). Otherwise = runB_prem_alloc2.sh. Figure B, PREM branch (23 Dec 2026): 2.5-D OPT5 time march, PREM TI + Q, dx 8.3 km, regular point source (thrust30)
# at 200 km, Nitsche-OPT at CMB/ICB (core = bm), signed axis rows, τ 7.5 s (12.5 s band), SLS fitted to 0.15 Hz.
# Serial m = 0, 1, 2; one thread; nice 10. Reference: ref1D_fine.jl (flexOPT 1-D OPT5 h 2.5 km, fmax 0.15).
cd "$(dirname $0)/../.."
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# 23 Dec 2026: m = 0 died at 16:08 in macOS libmalloc ("BUG IN LIBMALLOC: err == VM_RECLAIM_SUCCESS", xzone deferred
# reclaim, during a Julia GC sweep at ~15+ GB): deferred reclaim and the xzone allocator switched off for these runs.
export MallocDeferredReclaim=0 MallocSecureAllocator=0 MallocNanoZone=0
# 28 Dec 2026: m = 0 and m = 2 died again in xzm reclaim during the operator build (31 and 39 GB) with the two
# settings above; second try: nano zone off too, and a fixed GC heap hint for Julia (coordinator, 28 Dec).
export SPH25_SRC=mt SPH25_REFFILE=ref1D_mt_d200_thrust30_OPT5h2.5_Q_f0.15_dth5.0_phi30.0.jld2 SPH25_REFKEY=thrust30
export SPH25_DX=8.3 SPH25_TAU=7.5 SPH25_T0=30 SPH25_TMAX=2500 SPH25_SRCDEPTH=200 SPH25_PTSRC=regular SPH25_CORE=bm
export SPH25_SLS_FMAX=0.15 SPH25_REF_FMAX=0.15
for M in ${=SPH25_MS:-2}; do for ST in ${=SPH25_STAGES:-build march}; do echo "=== m=$M $ST start $(date)"; SPH25_STAGE=$ST SPH25_M=$M SPH25_VMODE=time nice -n 10 julia --project=. -t 1 --heap-size-hint=${SPH25_HEAPHINT:-40G} dev/spherical25D_dec2026/visco_vs_1D.jl; rc=$?; echo "=== m=$M $ST end $(date) exit $rc"; [ $rc = 0 ] || break; done; done
