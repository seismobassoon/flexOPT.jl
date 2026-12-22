#!/bin/bash
# dev/cutCells/nitsche3D/runSpaiGPU.sh (Claude, 22 Dec 2026, asked by N. Fuji): OPT5 + Nitsche on the 3-D layer (ph box, 500 m),
# explicit march on the GPU with the near27 + SPAI predictor (band 2 Δx, 3³), against the implicit march
# (helpers/cmame/outputs/ph3D/nitsche_layer3D_OPT5_500_implicit.log). Waits until the given PIDs (other jobs, 22 GB) have ended,
# at most 4 h, so that the 32–40 GB of this run do not make the machine swap.
cd "$(dirname "$0")/../../.."
O=dev/cutCells/outputs/nitsche3D; n=0
for p in "$@"; do while kill -0 $p 2>/dev/null && [ $n -lt 14400 ]; do sleep 30; n=$((n+30)); done; done
echo "[$(date +%T)] start (waited $n s)" >> $O/spaiGPU.queue
env CMAME_3D_SET=ph FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_NITSCHE=1 FLEXOPT_MARCH=lumped FLEXOPT_PREDICTOR=near27 FLEXOPT_CORRECTIONS=2 \
  FLEXOPT_P27_SPAI=2,1 FLEXOPT_GPU=metal FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_ROWS_RECIPE=1 FLEXOPT_OPERATOR_CACHE=0 CMAME_CFL=0.3 \
  FLEXOPT_MATRIX_FREE=1 FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_3D_DX=500 FLEXOPT_RHO=1 FLEXOPT_RHO_IT=100 \
  /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl layer3D --redo > $O/ph_nitsche_OPT5_500_spai21_metal.log 2>&1
echo "[$(date +%T)] done" >> $O/spaiGPU.queue
