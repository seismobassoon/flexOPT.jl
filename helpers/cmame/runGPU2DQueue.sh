#!/bin/bash
# helpers/cmame/runGPU2DQueue.sh (Claude, 20 Dec 2026): the 2-D lumped k = 2 cost runs of runTensorQueue.sh
# with the march on the GPU (FLEXOPT_GPU=metal, flexOPT.deviceCondensedMarch, Float32); construction on 8 threads.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
Q=$LOG/gpu2d_queue.log
go() { # case scheme dx cfls
  echo "[$(date +%T)] $1 $2 dx=$3 cfl=$4" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=$4 FLEXOPT_GPU=metal \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gpu_${1}_${2}_dx${3}.log 2>&1 || echo "  FAILED" >> $Q
}
go tilt0 OPT3 500 0.3,0.6,0.9
go tilt0 OPT5 500 0.3,0.6,0.9
go tilt0 OPT3 375 0.9
go tilt0 OPT5 375 0.9
go tilt0 OPT3 250 0.9
go tilt0 OPT5 250 0.45,0.6,0.9
go hill OPT3 500 0.3,0.6,0.9
go hill OPT5 500 0.3,0.6
echo "[$(date +%T)] queue done" >> $Q
go tilt0 OPT5 375 0.6,0.75   (added after the queue: 0.9 grows in Float32)
