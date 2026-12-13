#!/bin/bash
# helpers/cmame/runLumpedQueue2.sh (Claude-authored): lumped march, larger CFL, OPT3, finer Δx (after runLumpedQueue.sh).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
until grep -q "queue done" $LOG/lumped_queue.log 2>/dev/null; do sleep 20; done
run() { # march k scheme dx cfls
  echo "[$(date +%T)] $1 k=$2 $3 dx=$4 cfl=$5" >> $LOG/lumped_queue2.log
  env FLEXOPT_MARCH=$1 FLEXOPT_CORRECTIONS=$2 FLEXOPT_CUT_SCHEME=$3 FLEXOPT_TILT_DX=$4 CMAME_CFL=$5 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl tilt0 > $LOG/${1}${2}_$3_dx$4_cfl$5.log 2>&1 || echo "  FAILED" >> $LOG/lumped_queue2.log
}
run lumped 2 OPT5 500 1.2,1.5,2.0
run lumped 2 OPT3 500 0.0707,0.3,0.6,0.9,1.2
run lumped 2 OPT5 375 0.9
run lumped 2 OPT3 375 0.9
run lumped 2 OPT5 250 0.9
run lumped 2 OPT3 250 0.9
echo "[$(date +%T)] queue done" >> $LOG/lumped_queue2.log
