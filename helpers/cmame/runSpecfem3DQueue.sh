#!/bin/bash
# helpers/cmame/runSpecfem3DQueue.sh (Claude-authored, 16 Dec 2026): SPECFEM3D references of flat3D
# for the 3-D cost comparison: 1 km on one core, then 0.5 km on 8 MPI processes (reference) and
# 1 km on 8 MPI processes. SPECFEM3D rebuilt with MPI in ../othersPackages/specfem3d_build20261216.
cd "$(dirname "$0")/../.."
export SPECFEM3D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem3d_build20261216
LOG=helpers/cmame/outputs/cost3D
Q=$LOG/specfem3d_queue.log
go() { echo "[$(date +%T)] el=$1 nproc=$2" >> $Q
  FLEXOPT_SF3_ELEMENT=$1 FLEXOPT_SF3_NPROC=$2 julia --project=. dev/cutCells/specfem3DCases.jl flat3D > $LOG/specfem3d_el$1_np${2/,/x}.log 2>&1 || echo "  FAILED" >> $Q; }
go 1000 1,1
go 500 4,2
go 1000 4,2
echo "[$(date +%T)] queue done" >> $Q
