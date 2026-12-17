#!/bin/bash
# helpers/cmame/runLumpedQueue.sh (Claude-authored): lumped-march checks (corrections k, CFL) and LU at larger CFL.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; mkdir -p $LOG
run() { # march k scheme cfls
  echo "[$(date +%T)] $1 k=$2 $3 cfl=$4" >> $LOG/lumped_queue.log
  env FLEXOPT_MARCH=$1 FLEXOPT_CORRECTIONS=$2 FLEXOPT_CUT_SCHEME=$3 FLEXOPT_TILT_DX=500 CMAME_CFL=$4 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl tilt0 > $LOG/${1}${2}_$3_cfl$4.log 2>&1 || echo "  FAILED" >> $LOG/lumped_queue.log
}
run lumped 4 OPT5 0.15,0.3
run lumped 8 OPT5 0.15,0.3
run lu 2 OPT5 0.15,0.3
echo "[$(date +%T)] queue done" >> $LOG/lumped_queue.log
