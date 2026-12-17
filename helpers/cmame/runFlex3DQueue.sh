#!/bin/bash
# helpers/cmame/runFlex3DQueue.sh (Claude-authored, 16 Dec 2026): flexOPT 3-D OPT3 cut-cell runs of
# flat3D for the 3-D cost study (lumped explicit march, no operator cache: the assembly is timed).
#   helpers/cmame/runFlex3DQueue.sh "500:0.5 500:0.3 375:0.5"     (Δx:CFL pairs)
# Waits for the SPECFEM3D queue (runSpecfem3DQueue.sh) to finish first. Logs and /usr/bin/time -l
# (wall time, max RSS) in helpers/cmame/outputs/cost3D/flex_dx<Δx>_cfl<c>.log
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D
Q=$LOG/flex3d_queue.log
while ! grep -q "queue done" $LOG/specfem3d_queue.log 2>/dev/null; do sleep 30; done
for pair in $1; do
  dx=${pair%%:*}; cfl=${pair##*:}
  echo "[$(date +%T)] dx=$dx cfl=$cfl" >> $Q
  FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=${FLEXOPT_CORRECTIONS:-2} \
  FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=$cfl \
    /usr/bin/time -l julia --project=. -t ${FLEX3D_THREADS:-8} dev/cutCells/run3D.jl flat3D --redo \
    > $LOG/flex_dx${dx}_cfl${cfl}.log 2>&1 || echo "  FAILED" >> $Q
done
echo "[$(date +%T)] queue done" >> $Q
