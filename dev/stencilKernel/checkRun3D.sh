#!/usr/bin/env bash
# dev/stencilKernel/checkRun3D.sh -- validation of the fast sparse products in a full run (perf step 2)
#
# Three runs of dev/cutCells/run3D.jl for one case (default flat3D, --tiny), from the flexOPT root:
#   FLEXOPT_SPMV=csc      SparseArrays mul! (reference, 1 thread)
#   FLEXOPT_SPMV=csr      threaded CSR (2a)
#   FLEXOPT_SPMV=stencil  threaded stencil + CSR fallback for cut/extension rows (2b)
# then checks traces and BiCGStab iterations are bit-identical to csc and prints march times.
# The volume operator comes from the cache (perf step 1), so the runs are short.
#
#   FLEXOPT_CPU_RECIPE=1 bash dev/stencilKernel/checkRun3D.sh [case] [--tiny|--small|--standard]
set -euo pipefail
CASE=${1:-flat3D}
SIZE=${2:---tiny}
[ "$SIZE" = "--standard" ] && SIZE=""
cd "$(dirname "$0")/../.."
OUT=data/dev/stencilKernel/checkRun3D; mkdir -p "$OUT"
for K in csc csr stencil; do
    echo "=== FLEXOPT_SPMV=$K"
    FLEXOPT_SPMV=$K julia --project=. -t auto dev/cutCells/run3D.jl "$CASE" $SIZE --redo | tee "$OUT/$K.log"
    f=$(grep -o 'data/dev/cutCells/run3D_[0-9a-f]*\.jld2' "$OUT/$K.log" | tail -1)
    cp "$f" "$OUT/$K.jld2"
done
julia --project=. -e '
using JLD2, Printf
out = ARGS[1]
ref = load(joinpath(out, "csc.jld2"))
ok = true
@printf("csc      march %7.1f s\n", ref["marchTime"])
for lab in ("csr", "stencil")
    r = load(joinpath(out, "$lab.jld2"))
    same = keys(r["traces"]) == keys(ref["traces"]) && all(keys(ref["traces"])) do k
        a, b = ref["traces"][k], r["traces"][k]
        a.u1 == b.u1 && a.u2 == b.u2 && a.un == b.un
    end
    same &= r["solverIterations"] == ref["solverIterations"]
    @printf("%-8s march %7.1f s  (×%.1f)  %s\n", lab, r["marchTime"], ref["marchTime"] / r["marchTime"],
        same ? "traces and BiCGStab iterations BIT-IDENTICAL to csc" : "DIFFERENT from csc")
    global ok &= same
end
exit(ok ? 0 : 1)
' "$OUT"
