# The existing z-only matrix-free march of src/ (mfStencils, mfBuild, mfDeviceMarch), uncut box, all nodes material.
using SparseArrays
using .flexOPT: mfPreparedStub, mfStencils, mfBuild, mfPredictors, mfSourceMatrix, mfDeviceMarch, velocitySponge, CerjanBoundarySpec
const CUTSCHEME = Dict{String,Any}()
"`quickCentre`: lumped blocks per level instead of mfPredictors (same values away from the grid edges)."
function zonlySetup(sc, m; P, near27, quickCentre=false)
    n = size(m[1]); NP = prod(n); stub = mfPreparedStub(n)
    st, lev = mfStencils(get!(() -> flexOPT.CutCellScheme(schemeParams(sc)), CUTSCHEME, sc), m, n, stub)
    E = sparse(1:3NP, 1:3NP, ones(3NP)); e = Dict{Int,Vector{Tuple{Int,Float64}}}()
    op, irrR = mfBuild(st, lev, (A=e, L=e, R=e), NamedTuple[], trues(n), CartesianIndex{3}[], E, collect(1:NP), ones(NP), stub)
    if quickCentre
        B = [inv(dropdims(sum(st.A[:, :, :, l]; dims=3); dims=3)) for l in axes(st.A, 4)]; mid = lev[cld(NP, 2)]
        Bi = zeros(3, 3, NP); Threads.@threads for p in 1:NP; Bi[:, :, p] .= op.interior[p] ? B[lev[p]] : B[mid]; end
        pred = ((inverse_blocks=Bi,), nothing, nothing)
    else
        pred = mfPredictors(op; near27)
    end
    sp = velocitySponge(CerjanBoundarySpec((P, P, P), (P, P, P); damping=3.0 / P^2), n)
    (; op, irrR, pred, sp, stub, n, NP)
end
function zonlyRun(s, steps; src, rec, near27, backend, T, dir=(0.3, 0.5, 0.8), T0=25.0)
    lp = LinearIndices(s.n)[src]
    cols = [lp + (c - 1) * s.NP + (k - 1) * 3s.NP for k in 1:3 for c in 1:3]; vals = [dir[c] for k in 1:3 for c in 1:3]; slot = repeat(1:3, inner=3)
    R = mfSourceMatrix(s.op, s.irrR, cols, s.stub)
    nodes = Dict(@sprintf("r%03d", i) => ([LinearIndices(s.n)[I]], [1.0]) for (i, I) in enumerate(rec))
    out = mfDeviceMarch(s.op, s.pred..., R, vals, slot, 1.0, t -> ricker(t, 1 / T0, 1.2T0), nodes, steps, 1.0;
        corrections=2, sweeps=2, near27, backend, T, sponge=s.sp)
    tr = zeros(3, length(rec), steps); for i in eachindex(rec); tr[:, i, :] = out.rec[@sprintf("r%03d", i)][:, 2:end]; end
    (traces=tr, seconds=out.marchTime)
end
zonlyMarch(sc, m, steps; P, src, rec, near27, backend, T) = zonlyRun(zonlySetup(sc, m; P, near27), steps; src, rec, near27, backend, T)
