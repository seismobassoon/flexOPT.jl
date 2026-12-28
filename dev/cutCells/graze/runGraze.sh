#!/bin/bash
# dev/cutCells/graze/runGraze.sh (Claude, 22 Dec 2026, asked by N. Fuji): nodes grazed by the surface.
# (1) flat3D, small box, surface moved by δ Δx (FLEXOPT_SURFACE_OFFSET), no snapping: construction, ρ(I - QA), long explicit
#     march (10 s), misfit against δ = 0; OPT3 and OPT5. (2) hill3D, ph box, whole Gaussian tail (FLEXOPT_HILL_TAIL=1), snapping
#     ε = 0 and 1e-8 … 1e-1 (FLEXOPT_SNAP_EPS), implicit march as in Table 8; OPT3 and OPT5 at 500 m.
# Start detached: nohup dev/cutCells/graze/runGraze.sh > /dev/null 2>&1 &
cd "$(dirname "$0")/../../.."
export CMAME_3D_SET=ph
O=dev/cutCells/outputs/graze; mkdir -p $O; Q=$O/queue.log
say() { echo "[$(date +%T)] $*" >> $Q; }
base() { env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_CORRECTIONS=2 FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_ROWS_CACHE=0 FLEXOPT_3D_DX=500 \
    CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_ROWS_RECIPE=1 "$@"; }
for sch in OPT3 OPT5; do
  pred=""; [ $sch = OPT5 ] && pred="FLEXOPT_PREDICTOR=near27"
  for d in 0 1e-1 1e-2 1e-3 1e-4 1e-6 1e-8 -1e-1 -1e-2 -1e-4 -1e-6 -1e-8; do
    say "flat $sch δ=$d"
    base FLEXOPT_CUT_SCHEME=$sch FLEXOPT_MARCH=lumped $pred FLEXOPT_RHO=1 FLEXOPT_RHO_IT=100 FLEXOPT_3D_DURATION=10 FLEXOPT_SURFACE_OFFSET=$d \
      julia --project=. -t 4 dev/cutCells/run3D.jl flat3D --small --redo > $O/flat_${sch}_d$d.log 2>&1 || say "  FAILED"
  done
done
say "flat done"
for sch in OPT3 OPT5; do
  for e in 0 1e-8 1e-6 1e-4 1e-3 1e-2 1e-1; do
    say "hill $sch ε=$e"
    base FLEXOPT_CUT_SCHEME=$sch FLEXOPT_MARCH=bicgstab FLEXOPT_HILL_TAIL=1 FLEXOPT_SNAP_EPS=$e \
      julia --project=. -t 6 dev/cutCells/run3D.jl hill3D --redo > $O/hill_${sch}_eps$e.log 2>&1 || say "  FAILED"
  done
done
say "queue done"
