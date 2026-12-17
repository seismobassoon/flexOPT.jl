#!/bin/bash
# helpers/cmame/runTensorQueueLU.sh (Claude-authored, 16 Dec 2026): the LU and lumped k = 1 cost rows
# rerun with the numeric-tensor assembly (after runTensorQueue.sh), so every row of fig_cost uses it.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
Q=$LOG/tensor_queue_lu.log
run() { echo "[$(date +%T)] $*" >> $Q; }
go() { # march k case scheme dx cfls
  run "$1 k=$2 $3 $4 dx=$5 cfl=$6"
  if [ "$6" = "-" ]; then C=""; else C="CMAME_CFL=$6"; fi
  env FLEXOPT_MARCH=$1 FLEXOPT_CORRECTIONS=$2 FLEXOPT_CUT_SCHEME=$4 FLEXOPT_TILT_DX=$5 $C \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $3 > $LOG/tensorlu_${1}${2}_${3}_${4}_dx${5}.log 2>&1 || echo "  FAILED" >> $Q
}
go lumped 1 tilt0 OPT3 500 0.3,0.6,0.9
go lumped 1 tilt0 OPT5 500 0.15,0.3,0.6
go lumped 1 hill OPT3 500 0.3,0.6
go lumped 1 hill OPT5 500 0.3
go lu 0 tilt0 OPT3 500 -
go lu 0 tilt0 OPT5 500 -
go lu 0 tilt0 OPT5 500 0.15,0.3,0.6
go lu 0 hill OPT3 500 -
go lu 0 hill OPT5 500 -
go lu 0 tilt0 OPT3 375 -
go lu 0 tilt0 OPT5 375 -
go lu 0 tilt0 OPT3 250 -
go lu 0 tilt0 OPT5 250 -
run "queue done"
