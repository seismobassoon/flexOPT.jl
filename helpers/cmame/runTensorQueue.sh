#!/bin/bash
# helpers/cmame/runTensorQueue.sh (Claude-authored, 16 Dec 2026): reruns the lumped k = 2 cost rows
# after the numeric-tensor assembly (commit 05a1067), to refresh the construction times of fig_cost.
# The previous timing files are kept in outputs/cost/before_tensorAssembly_20261216/.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
Q=$LOG/tensor_queue.log
run() { echo "[$(date +%T)] $*" >> $Q; }
go() { # case scheme dx cfls
  run "$1 $2 dx=$3 cfl=$4"
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=$4 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/tensor_${1}_${2}_dx${3}.log 2>&1 || echo "  FAILED" >> $Q
}
go tilt0 OPT3 500 0.0707,0.3,0.6,0.9
go tilt0 OPT5 500 0.0707,0.15,0.3,0.45,0.6,0.75,0.9
go tilt0 OPT3 375 0.9
go tilt0 OPT5 375 0.9
go tilt0 OPT3 250 0.9
go tilt0 OPT5 250 0.45,0.6,0.9
go hill OPT3 500 0.3,0.6,0.9
go hill OPT5 500 0.3,0.6
run "queue done"
