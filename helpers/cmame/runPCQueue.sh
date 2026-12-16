#!/bin/bash
# helpers/cmame/runPCQueue.sh (Claude-authored, 16 Dec 2026): GT98-style collocated predictor-corrector
# (lumped-future predictor + k corrections, dev/stencilKernel/lumpedMarch.jl) for the cost figure:
# k = 1 on tilt0 and k = 1, 2 on the hill, Δx = 500 m, OPT3 and OPT5 (k = 2 tilt0 rows already exist).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
Q=$LOG/pc_queue.log
run() { echo "[$(date +%T)] $*" >> $Q; }
go() { # case scheme k cfls tag
  run "$1 $2 k=$3 cfl=$4"
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$3 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=500 CMAME_CFL=$4 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/pc_${1}_${2}_k${3}.log 2>&1 || echo "  FAILED" >> $Q
}
go hill OPT3 2 0.3,0.6,0.9
go hill OPT5 2 0.3,0.6
go tilt0 OPT3 1 0.3,0.6,0.9
go tilt0 OPT5 1 0.15,0.3,0.6
go hill OPT3 1 0.3,0.6
go hill OPT5 1 0.3
run "queue done"
