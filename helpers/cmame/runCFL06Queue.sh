#!/bin/bash
# helpers/cmame/runCFL06Queue.sh (Claude, 20 Dec 2026): missing CFL 0.6 runs of the flat 2-D benchmark, so that
# Fig. 15 / Table 7 use CFL 0.6 on every grid (Nobu, 20 Dec). CPU: 8 threads; GPU: Metal, Float32.
# (OPT5 375 m GPU at CFL 0.6 already exists: flex_OPT5_tilt0_dx375_t8_lumped2_gpumetal_cfl0.6.jld2)
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
Q=$LOG/cfl06_queue.log
go() { # case scheme dx cfl gpu(""|metal)
  echo "[$(date +%T)] $1 $2 dx=$3 cfl=$4 gpu=$5" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=$4 ${5:+FLEXOPT_GPU=$5} \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/cfl06_${1}_${2}_dx${3}_${5:-cpu}.log 2>&1 || echo "  FAILED" >> $Q
}
go tilt0 OPT3 375 0.6
go tilt0 OPT3 250 0.6
go tilt0 OPT5 375 0.6
go tilt0 OPT3 375 0.6 metal
go tilt0 OPT3 250 0.6 metal
echo "[$(date +%T)] queue done" >> $Q
