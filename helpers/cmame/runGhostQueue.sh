#!/bin/bash
# helpers/cmame/runGhostQueue.sh (Claude, 20 Dec 2026; Nobu: errors with the σ·n = 0 ghosts of
# src/cutCells/ghostBoundaries.jl, band 5, and cubic receivers, before redoing the timings). CPU, 8 threads, CFL 0.6.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/ghost_queue.log
go() { # case scheme dx k ghost(0|1)
  echo "[$(date +%T)] $1 $2 dx=$3 k=$4 ghost=$5" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$4 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=$5 FLEXOPT_GHOST_BAND=5 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gq_${1}_${2}_dx${3}_k${4}_g${5}.log 2>&1 || echo "  FAILED" >> $Q
  grep -q "RUN FAILED" $LOG/gq_${1}_${2}_dx${3}_k${4}_g${5}.log && echo "  RUN FAILED: $(grep 'RUN FAILED' $LOG/gq_${1}_${2}_dx${3}_k${4}_g${5}.log)" >> $Q
}
go hill OPT5 500 2 0
go hill OPT3 500 2 0
for g in 1; do
  for s in OPT5 OPT3; do for d in 500 375 250; do go tilt0 $s $d 2 $g; done; go hill $s 500 2 $g; done
done
go hill OPT5 500 4 1
echo "[$(date +%T)] queue done" >> $Q
