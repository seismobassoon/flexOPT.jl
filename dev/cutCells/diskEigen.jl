# dev/cutCells/diskEigen.jl -- why does the OPT5 cut-cell free surface of a DISK grow after 600–900 s
# (dev/new_Paul_models, 19 Dec)? Small homogeneous disk (radius Rc cells), scaled coordinates
# (dx = 1, ρ = 1, vs = 1, vp = √3), the full OPT5 time-marching system with the cut-cell rows of
# src/cutCells exactly as dev/new_Paul_models builds them, and the EIGENVALUES of the one-step
# amplification matrix  G = [0 I; −A⁻¹L₁ −A⁻¹L₂]  (A u^{n+1} + L₁ u^{n-1} + L₂ u^n = 0).
# |λ| > 1 = a growing mode; its eigenvector says where it lives (cut nodes, extended void nodes,
# interior). Variants by ENV:
#   DISK_R (cells, 12), DISK_SURFACE (cut | zigzag | pinned), DISK_EXT (cubic | quadratic | linear | constant),
#   DISK_CFL (0.3), DISK_SHIFT (fraction of a cell the circle is shifted off the grid centre, 0.37)
#   julia --project=. dev/cutCells/diskEigen.jl
if !@isdefined(flexopt_root)
    flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
    import Pkg; Pkg.activate(flexopt_root; io=devnull)
end
include(joinpath(@__DIR__, "env.jl"))
using LinearAlgebra, SparseArrays, Printf

Rc = parse(Float64, get(ENV, "DISK_R", "12"))
surface = Symbol(get(ENV, "DISK_SURFACE", "cut"))
ext = Symbol(get(ENV, "DISK_EXT", "cubic"))
cfl = parse(Float64, get(ENV, "DISK_CFL", "0.3"))
shift = parse(Float64, get(ENV, "DISK_SHIFT", "0.37"))
shapeKind = Symbol(get(ENV, "DISK_SHAPE", "disk"))     # disk | plane (box, surface z = shift tilted by DISK_TILT degrees, other box sides pinned)
tilt = deg2rad(parse(Float64, get(ENV, "DISK_TILT", "0")))
testSide = Symbol(get(ENV, "DISK_TEST", "target"))     # target (src applyAggregation) | transpose (rows added with the extension weights)

"applyAggregation with the test side transposed to the trial extension: row(J_m) += w_m row(I)."
function applyAggregationTransposed(prepared, aggregation)
    NF, NP = prepared.NField, prepared.NpointsSpace
    PL = LinearIndices(prepared.spaceShape); res = LinearIndices((NF, NP))
    nrows = size(prepared.A_unknown, 1)
    Is, Js, Vs = Int[], Int[], Float64[]
    for a in aggregation
        a.aggregate || continue
        lp = PL[a.node]
        for (J, w) in a.extension, f in 1:NF
            push!(Is, res[f, PL[J]]); push!(Js, res[f, lp]); push!(Vs, w)
        end
    end
    P = sparse(1:nrows, 1:nrows, ones(nrows), nrows, nrows) + sparse(Is, Js, Vs, nrows, nrows)
    pre = merge(prepared, (A_unknown = P * prepared.A_unknown, L_known = P * prepared.L_known, R_force = P * prepared.R_force))
    return flexOPT.applyAggregation(pre, aggregation; aggregate_test = false)
end
vp, vs, ρ = sqrt(3.0), 1.0, 1.0
dt = cfl / (sqrt(2) * vp)

opt5 = Dict{String,Any}(
    "famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
    "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 5, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1))
eqKind = get(ENV, "DISK_EQ", "elastic")             # elastic | acoustic (scalar ∂t²u − v²Δu, Neumann surface)
if eqKind == "acoustic"
    opt5["famousEquationType"] = "2DacousticTime"
end
ENV["FLEXOPT_CPU_RECIPE"] = "1"
recipe = cachedRecipe(opt5, eqKind == "acoustic" ? "acoustic2D_OPT5" : "elastic2D_OPT5")

half = ceil(Int, Rc) + 6
xs = collect(Float64, -half:half); n = length(xs); shape = (n, n)
cx, cz = shift, 0.61 * shift
rad = [hypot(x - cx, z - cz) for x in xs, z in xs]
s2 = dt^2                                            # (Δt/Δx)² with Δx = 1
models = eqKind == "acoustic" ? [fill(vs * dt, shape)] : [fill(ρ, shape), fill(ρ * (vp^2 - 2vs^2) * s2, shape), fill(ρ * vs^2 * s2, shape)]
# DISK_SHAPE=inclusion: no free surface at all; box with the outer 3 rings pinned, a circular inclusion of radius
# Rc with μ × DISK_MUFAC (0 = fluid) and ρ, λ unchanged, sharp (node values): the plain volume operator
muFac = parse(Float64, get(ENV, "DISK_MUFAC", "0.0"))
if get(ENV, "DISK_SHAPE", "disk") == "inclusion"
    for I in CartesianIndices(shape)
        hypot(xs[I[1]] - shift, xs[I[2]] - 0.61shift) < Rc && (models[3][I] *= muFac)
    end
end
tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
family = (models = models, modelPoints = getModelPoints(models[1], 5, tm), Δ = (1.0, 1.0, 1.0), modelName = "diskEigen")
volume = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe, "modelFam" => family,
    "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
    "representation" => "matrixfree"))["numOperators"]; free_surface_spacing = (1.0, 1.0))
phi = shapeKind === :plane ? (r -> -sin(tilt) * r[1] + cos(tilt) * r[2] - shift) : (r -> hypot(r[1] - cx, r[2] - cz) - Rc)
ls = flexOPT.levelSetFromFunction(phi, (xs, xs))
scheme = flexOPT.CutCellScheme(opt5)
geom = flexOPT.CutCellGeometry(ls; maxDegree = scheme.maxDegree, zigzag = surface === :zigzag)
solid = BitArray(flexOPT.sideMask(geom.levelSet))
cut = flexOPT.cutNodes(geom); cutSet = Set(cut)
agg = surface === :pinned ? [] : flexOPT.sliverAggregation(geom; extension = ext, reach = 2)
# DISK_LS = m (>0): replace the extension by a least-squares polynomial of the same degree on m nodes along the same direction
lsN = parse(Int, get(ENV, "DISK_LS", "0"))
if lsN > 0
    agg = map(agg) do a
        q = length(a.extension) - 1
        J0 = a.extension[1][1]; o = length(a.extension) > 1 ? a.extension[2][1] - J0 : nothing
        o === nothing && return a
        k = round(Int, norm(Tuple(J0 - a.node)) / norm(Tuple(o)))
        nodesL = CartesianIndex{2}[]
        for m in 0:lsN-1
            K = J0 + m * o
            (checkbounds(Bool, solid, K) && solid[K]) || break
            push!(nodesL, K)
        end
        length(nodesL) <= q + 1 && return a
        sN = [Float64(k + m) for m in 0:length(nodesL)-1]
        V = [s^j for s in sN, j in 0:q]
        w = (V' \ [j == 0 ? 1.0 : 0.0 for j in 0:q])          # minimum-norm weights reproducing degree q at s = 0
        w = V * ((V' * V) \ [0.0^j for j in 0:q])
        (; a.node, a.target, extension = [(nodesL[m], w[m]) for m in eachindex(nodesL)], a.aggregate)
    end
end
# DISK_EXT2 = degree (0..3) of the extension of void nodes whose nearest material node is ≥ 2 steps away
ext2 = parse(Int, get(ENV, "DISK_EXT2", "-1"))
if ext2 >= 0
    agg = map(agg) do a
        length(a.extension) > 1 || return a
        J0 = a.extension[1][1]; o = a.extension[2][1] - J0
        k = round(Int, maximum(abs.(Tuple(J0 - a.node))) / maximum(abs.(Tuple(o))))
        (k >= 2 && length(a.extension) > ext2 + 1) || return a
        sN = [Float64(k + m) for m in 0:ext2]
        w = [prod((0.0 - sN[j]) / (sN[m] - sN[j]) for j in eachindex(sN) if j != m; init = 1.0) for m in eachindex(sN)]
        (; a.node, a.target, extension = [(J0 + (m - 1) * o, w[m]) for m in eachindex(sN)], a.aggregate)
    end
end
aggTest = get(ENV, "DISK_AGGTEST", "1") == "1"

# DISK_GHOST = q (≥ 1): boundary-condition ghosts. Every void node of `agg` gets, instead of the column
# extrapolation, the value at its position of a polynomial of total degree q, fitted (Gaussian-weighted least
# squares, DISK_GRAD cells radius) on the material nodes around its foot point x_b on the surface and
# CONSTRAINED to satisfy the free-surface condition at x_b with the exact normal: ∂u/∂n = 0 (acoustic) or
# σ·n = 0 (elastic, couples u_x and u_z). Stored as `ghost` = (node, target, aggregate, w) with
# w[(fdst)] = [(J, fsrc, weight), ...].
ghostQ = parse(Int, get(ENV, "DISK_GHOST", "0"))
ghostR = parse(Float64, get(ENV, "DISK_GRAD", "3.5")); ghostSig = parse(Float64, get(ENV, "DISK_GSIG", "2.0"))
ghosts = nothing
if ghostQ > 0 && !isempty(agg)
    NFg = eqKind == "acoustic" ? 1 : 2
    expo = [(a, b) for d in 0:ghostQ for a in d:-1:0 for b in [d - a]]
    nb = length(expo)
    lamR, muR = vp^2 - 2vs^2, vs^2
    centre = shapeKind === :plane ? nothing : (cx, cz)
    solidList = [I for I in CartesianIndices(shape) if solid[I]]
    ghosts = map(agg) do a
        xI = (xs[a.node[1]], xs[a.node[2]])
        if shapeKind === :plane
            nrm = (-sin(tilt), cos(tilt)); d = phi(xI)
        else
            rr = hypot(xI[1] - cx, xI[2] - cz); nrm = ((xI[1] - cx) / rr, (xI[2] - cz) / rr); d = rr - Rc
        end
        xb = (xI[1] - d * nrm[1], xI[2] - d * nrm[2])
        pts = [J for J in solidList if hypot(xs[J[1]] - xb[1], xs[J[2]] - xb[2]) <= ghostR]
        mono(p) = [(p[1] - xb[1])^e[1] * (p[2] - xb[2])^e[2] for e in expo]
        V = reduce(vcat, [mono((xs[J[1]], xs[J[2]]))' for J in pts])
        Wt = Diagonal([exp(-(hypot(xs[J[1]] - xb[1], xs[J[2]] - xb[2]) / ghostSig)^2) for J in pts])
        # constraint points: x_b and x_b ± k·t along the tangent (DISK_GPTS = k max, 0 = x_b only); on a circle the
        # extra points are put back on the surface with their own normals
        kmax = parse(Int, get(ENV, "DISK_GPTS", "0")); hstep = parse(Float64, get(ENV, "DISK_GSTEP", "1.0"))
        tng = (-nrm[2], nrm[1])
        cpts = Tuple{NTuple{2,Float64},NTuple{2,Float64}}[]
        for k in -kmax:kmax
            p = (xb[1] + k * hstep * tng[1], xb[2] + k * hstep * tng[2]); nn = nrm
            if shapeKind !== :plane
                rr = hypot(p[1] - cx, p[2] - cz); nn = ((p[1] - cx) / rr, (p[2] - cz) / rr)
                p = (cx + Rc * nn[1], cz + Rc * nn[2])
            end
            push!(cpts, (p, nn))
        end
        dmx(p) = [e[1] == 0 ? 0.0 : e[1] * (p[1] - xb[1])^(e[1] - 1) * (p[2] - xb[2])^e[2] for e in expo]
        dmz(p) = [e[2] == 0 ? 0.0 : e[2] * (p[1] - xb[1])^e[1] * (p[2] - xb[2])^(e[2] - 1) for e in expo]
        if NFg == 1
            C = reduce(vcat, [(nn[1] .* dmx(p) .+ nn[2] .* dmz(p))' for (p, nn) in cpts])
            Vb = V; Wb = Wt
        else
            rowsC = Vector{Float64}[]
            for (p, nn) in cpts
                gx, gz = dmx(p), dmz(p)        # u_x = c_x·m, u_z = c_z·m
                # σxx = (λ+2μ) ∂x u_x + λ ∂z u_z ; σzz = λ ∂x u_x + (λ+2μ) ∂z u_z ; σxz = μ(∂z u_x + ∂x u_z)
                push!(rowsC, vcat((lamR + 2muR) * nn[1] .* gx .+ muR * nn[2] .* gz, lamR * nn[1] .* gz .+ muR * nn[2] .* gx))
                push!(rowsC, vcat(muR * nn[1] .* gz .+ lamR * nn[2] .* gx, muR * nn[1] .* gx .+ (lamR + 2muR) * nn[2] .* gz))
            end
            C = reduce(vcat, [r' for r in rowsC])
            Vb = [V zeros(size(V)); zeros(size(V)) V]; Wb = Diagonal(vcat(diag(Wt), diag(Wt)))
        end
        Z = nullspace(C)
        S = Z * pinv(sqrt(Wb) * Vb * Z) * sqrt(Wb)          # coefficients from sampled values
        eI = mono(xI)
        w = Dict{Int,Vector{Tuple{CartesianIndex{2},Int,Float64}}}()
        np_ = length(pts)
        for fd in 1:NFg
            e = zeros(NFg * nb); e[(fd - 1) * nb + 1:fd * nb] .= eI
            row = e' * S
            w[fd] = [(pts[mod1(c, np_)], (c - 1) ÷ np_ + 1, row[c]) for c in eachindex(row) if abs(row[c]) > 1e-14]
        end
        (; a.node, a.target, a.aggregate, w)
    end
    maxw = maximum(maximum(abs(t[3]) for t in g.w[1]) for g in ghosts)
    @printf("BC ghosts: degree %d, radius %.1f, %d void nodes, largest weight %.2f\n", ghostQ, ghostR, length(ghosts), maxw)
end

"applyAggregation for coupled ghost weights."
function applyGhosts(prepared, ghosts)
    NF, NP = prepared.NField, prepared.NpointsSpace
    PL = LinearIndices(prepared.spaceShape); res = LinearIndices((NF, NP)); nrows = size(prepared.A_unknown, 1)
    Is, Js, Vs = Int[], Int[], Float64[]
    for g in ghosts
        (g.aggregate && aggTest) || continue
        if testSide === :transpose            # row(J, fs) += w · row(node, f): the test side sees the ghost map
            for f in 1:NF, (J, fs, w) in g.w[f]; push!(Is, res[fs, PL[J]]); push!(Js, res[f, PL[g.node]]); push!(Vs, w); end
        else
            for f in 1:NF; push!(Is, res[f, PL[g.target]]); push!(Js, res[f, PL[g.node]]); push!(Vs, 1.0); end
        end
    end
    P = sparse(1:nrows, 1:nrows, ones(nrows), nrows, nrows) + sparse(Is, Js, Vs, nrows, nrows)
    A, L, R = P * prepared.A_unknown, P * prepared.L_known, P * prepared.R_force
    con = Int[]; Ic, Jc, Vc = Int[], Int[], Float64[]
    for g in ghosts, f in 1:NF
        r = res[f, PL[g.node]]; push!(con, r)
        push!(Ic, r); push!(Jc, PL[g.node] + (f - 1) * NP); push!(Vc, 1.0)
        for (J, fs, w) in g.w[f]; push!(Ic, r); push!(Jc, PL[J] + (fs - 1) * NP); push!(Vc, -w); end
    end
    keep = ones(nrows); keep[con] .= 0
    D = spdiagm(0 => keep)
    A = D * A + sparse(Ic, Jc, Vc, nrows, size(A, 2)); L = D * L; R = D * R
    return merge(prepared, (A_unknown = A, L_known = L, R_force = R))
end
extd = Set(a.node for a in agg)
if get(ENV, "DISK_SHAPE", "disk") == "inclusion"
    solid = trues(shape); agg = []; cut = CartesianIndex{2}[]; cutSet = Set(cut); extd = Set{CartesianIndex{2}}()
    system = flexOPT.pinRows(volume, [I for I in CartesianIndices(shape) if I[1] <= 3 || I[1] > n - 3 || I[2] <= 3 || I[2] > n - 3])
elseif surface === :pinned
    system = flexOPT.pinRows(volume, [I for I in CartesianIndices(shape) if !solid[I]])
else
    far = [I for I in CartesianIndices(shape) if !solid[I] && !(I in cutSet) && !(I in extd)]
    if shapeKind === :plane          # Dirichlet box: pin the outer 3 rings on the material side (away from the surface rows)
        for I in CartesianIndices(shape)
            i, k = Tuple(I)
            (i <= 4 || i > n - 4 || k <= 3) && push!(far, I)          # Dirichlet walls, solid and void alike
        end
        global rad = [Rc + phi((x, z)) for x in xs, z in xs]
    end
    rows = flexOPT.cutCellRows(scheme, geom, cut, models, volume)
    inst = get(ENV, "DISK_FULLROWS", "0") == "1" ? volume : flexOPT.installRows(volume, rows)
    aggd = ghosts !== nothing ? applyGhosts(inst, ghosts) :
        testSide === :transpose ? applyAggregationTransposed(inst, agg) : flexOPT.applyAggregation(inst, agg; aggregate_test = aggTest)
    system = flexOPT.pinRows(aggd, far)
end
A = flexOPT.materializeConstantMatrix(system; sparse_output = true)
Np = system.NpointsSpace; L = system.L_known                  # columns: (point, field, level)
@printf("disk R = %.1f cells (shift %.2f), surface %s, extension %s, test side %s, cfl %.2f: %d nodes, %d solid, %d cut, %d extended; A %d×%d, L %d×%d\n",
    Rc, shift, surface, ext, testSide, cfl, Np, count(solid), length(cut), length(extd), size(A)..., size(L)...)
Ad = Matrix(A); Ld = Matrix(L)
NFd = system.NField
size(Ld, 2) == 2NFd * Np || error("unexpected L layout")
idx(f, lev) = (1:Np) .+ (f - 1) * Np .+ (lev - 1) * NFd * Np
L1 = Ld[:, vcat([idx(f, 1) for f in 1:NFd]...)]; L2 = Ld[:, vcat([idx(f, 2) for f in 1:NFd]...)]
# unknown ordering of A: check it is (point, field) with point fastest, as reshape(u, Np, 2) in the marches
F = lu(Ad)
B1 = -(F \ L1); B2 = -(F \ L2)
N = NFd * Np
G = [zeros(N, N) Matrix(I, N, N); B1 B2]
λ = eigvals(G)
mags = abs.(λ); ord = sortperm(mags, rev = true)
@printf("largest |λ|: %s\n", join([@sprintf("%.6f", mags[ord[k]]) for k in 1:8], "  "))
nGrow = count(>(1 + 1e-9), mags)
@printf("modes with |λ| > 1+1e-9: %d   (growth per unit time of the worst: %.3e, i.e. ×%.2f per 100 s at dt %.3f)\n",
    nGrow, log(mags[ord[1]]) / dt, mags[ord[1]]^(100 / dt), dt)
if nGrow > 0
    E = eigen(G)
    k = argmax(abs.(E.values)); v = E.vectors[N+1:2N, k]              # u^{n+1} part
    w = sum(abs2.(v[(f-1)*Np+1:f*Np]) for f in 1:NFd); w ./= sum(w)
    CI = CartesianIndices(shape)
    cls(I) = I in cutSet ? (solid[I] ? "cut-solid" : "cut-void") : I in extd ? "extended" : solid[I] ? "interior" : "pinned"
    share = Dict{String,Float64}()
    for p in 1:Np; share[cls(CI[p])] = get(share, cls(CI[p]), 0.0) + w[p]; end
    @printf("worst mode λ = %.6f %+.6fi; energy share: %s\n", real(E.values[k]), imag(E.values[k]),
        join(["$(c) $(round(100s, digits=1))%" for (c, s) in sort(collect(share), by = x -> -x[2])], ", "))
    ws = [solid[CI[p]] ? w[p] : 0.0 for p in 1:Np]; ws ./= sum(ws)
    dpth = [solid[CI[p]] ? Rc - rad[CI[p]] : NaN for p in 1:Np]
    @printf("   on solid nodes only: depth < 1 cell %.1f%%, 1-2 %.1f%%, 2-4 %.1f%%, deeper %.1f%%\n",
        100sum(ws[p] for p in 1:Np if solid[CI[p]] && dpth[p] < 1; init=0.0),
        100sum(ws[p] for p in 1:Np if solid[CI[p]] && 1 <= dpth[p] < 2; init=0.0),
        100sum(ws[p] for p in 1:Np if solid[CI[p]] && 2 <= dpth[p] < 4; init=0.0),
        100sum(ws[p] for p in 1:Np if solid[CI[p]] && dpth[p] >= 4; init=0.0))
    top = sortperm(w, rev = true)[1:6]
    for p in top
        I = CI[p]; @printf("   node %s r = %.2f  %s  %.1f%%\n", Tuple(I), rad[I], cls(I), 100w[p])
    end
end

# ---------------------------------------------------------------------------------------------
# Semi-discrete operator on the material nodes: A u⁺ + L₂ u + L₁ u⁻ = 0 with u(t ± Δt) gives
# M = (A + L₁)/2, K = A + L₁ + L₂ (Δt = 1 in the recipe, materials scaled by Δt²), condensed with
# the extension u = E u_s. ω² = eig(K, M)/Δt² in units (vs/Δx)². DISK_MODES=1: compare with the
# analytic modes of a free homogeneous disk (plane strain); DISK_SYM=1: symmetrise K and M.
if get(ENV, "DISK_MODES", "0") == "1"
    LIg = LinearIndices(shape)
    solidPts = [LIg[I] for I in CartesianIndices(shape) if solid[I]]; Ns = length(solidPts)
    red = zeros(Int, Np); red[solidPts] .= 1:Ns
    Ei, Ej, Ev = Int[], Int[], Float64[]
    for f in 1:2, (k, p) in enumerate(solidPts); push!(Ei, p + (f - 1) * Np); push!(Ej, k + (f - 1) * Ns); push!(Ev, 1.0); end
    if ghosts === nothing
        for a in agg, f in 1:2, (J, w) in a.extension
            push!(Ei, LIg[a.node] + (f - 1) * Np); push!(Ej, red[LIg[J]] + (f - 1) * Ns); push!(Ev, w)
        end
    else
        for g in ghosts, f in 1:2, (J, fs, w) in g.w[f]
            push!(Ei, LIg[g.node] + (f - 1) * Np); push!(Ej, red[LIg[J]] + (fs - 1) * Ns); push!(Ev, w)
        end
    end
    E = Matrix(sparse(Ei, Ej, Ev, 2Np, 2Ns))
    rowsS = vcat(solidPts, solidPts .+ Np)           # A rows: field-major? check below
    # row layout of A: residual (field, point) -> (p-1)*NF + f in src (applyAggregation uses LinearIndices((NF, NP)))
    rowsS = [(p - 1) * 2 + f for f in 1:2 for p in solidPts]
    Kd = (Ad .+ L1 .+ L2)[rowsS, :] * E
    Md = ((Ad .+ L1) ./ 2)[rowsS, :] * E
    sk = norm(Kd - Kd') / norm(Kd); skM = norm(Md - Md') / norm(Md)
    interior = [k for (k, p) in enumerate(solidPts) if rad[CartesianIndices(shape)[p]] < Rc - 3]
    iiK = vcat(interior, interior .+ Ns)
    @printf("K skew/|K| = %.2e (interior block %.2e), M skew/|M| = %.2e\n", sk,
        norm(Kd[iiK, iiK] - Kd[iiK, iiK]') / norm(Kd[iiK, iiK]), skM)
    if get(ENV, "DISK_SYM", "0") == "1"
        Kd = (Kd + Kd') / 2; Md = (Md + Md') / 2
        println("K, M symmetrised")
    end
    ω2 = eigvals(Kd, Md) ./ dt^2
    @printf("ω² with Im ≠ 0: %d, most unstable Im√ω² = %.3e, min Re ω² = %.3e\n",
        count(z -> abs(imag(z)) > 1e-8 * abs(z), ω2), maximum(abs.(imag.(sqrt.(complex.(ω2))))), minimum(real.(ω2)))
    let z = sqrt.(complex.(ω2)); o = sortperm(abs.(imag.(z)), rev = true)[1:min(10, length(z))]
        println("   most unstable (Re ω, Im ω): ", join([@sprintf("(%.3f, %.1e)", real(z[k]), abs(imag(z[k]))) for k in o], " "))
        @printf("   largest Re ω of the operator: %.3f; unstable modes with Re ω < 1.2: %d\n", maximum(real.(z)),
            count(k -> abs(imag(z[k])) > 1e-6 && real(z[k]) < 1.2, eachindex(z)))
    end
    ωd = sort(real.(sqrt.(complex.(ω2))))
    ωd = ωd[ωd .> 1e-3]
    # analytic free disk (plane strain), radius Rc, vp, vs
    besselJ(n, x) = (m = 2000; τ = range(0, π; length = m + 1); s = cos.(n .* τ .- x .* sin.(τ));
        (sum(s) - (s[1] + s[end]) / 2) * π / m / π)
    function dispDet(ω, n)
        kp, ks, a = ω / vp, ω / vs, Rc
        λm, μm = ρ * (vp^2 - 2vs^2), ρ * vs^2
        J(x) = besselJ(n, x); dJ(x) = (besselJ(n - 1, x) - besselJ(n + 1, x)) / 2
        d2J(x) = -dJ(x) / x - (1 - n^2 / x^2) * J(x)
        f, f1, f2 = J(kp * a), kp * dJ(kp * a), kp^2 * d2J(kp * a)
        g, g1, g2 = J(ks * a), ks * dJ(ks * a), ks^2 * d2J(ks * a)
        m11 = -λm * kp^2 * f + 2μm * f2;  m12 = 2μm * (n * g1 / a - n * g / a^2)
        m21 = -2n * f1 / a + 2n * f / a^2; m22 = -n^2 * g / a^2 - g2 + g1 / a
        return m11 * m22 - m12 * m21
    end
    ωmax = 1.2 * vs * 1.0        # a few points per wavelength: ω ≤ ~1.2 (λ_s ≥ 5 Δx)
    ana = Float64[]
    for nn in 0:40
        w0 = max(0.02, 0.6nn * vs / Rc); w0 >= ωmax && break
        grid = range(w0, ωmax; length = 1500); v = [dispDet(w, nn) for w in grid]
        for j in 1:length(grid)-1
            if sign(v[j]) != sign(v[j+1])
                lo, hi = grid[j], grid[j+1]
                for _ in 1:50; mid = (lo + hi) / 2; sign(dispDet(mid, nn)) == sign(dispDet(lo, nn)) ? (lo = mid) : (hi = mid); end
                w = (lo + hi) / 2
                append!(ana, nn == 0 ? [w] : [w, w])
            end
        end
    end
    sort!(ana)
    nCmp = min(length(ana), length(ωd), parse(Int, get(ENV, "DISK_NCMP", "60")))
    rel = abs.(ωd[1:nCmp] .- ana[1:nCmp]) ./ ana[1:nCmp]
    @printf("first %d modes (ω ≤ %.2f vs/Δx): max rel error %.2e, median %.2e\n", nCmp, ana[nCmp], maximum(rel), sort(rel)[nCmp ÷ 2 + 1])
    for k in (1, 2, 3, 5, 10, 20, 40, nCmp)
        k <= nCmp && @printf("   mode %2d: analytic %.5f  discrete %.5f  (%.1e)\n", k, ana[k], ωd[k], rel[k])
    end
end

# DISK_DAMP = γ > 0: surface-band hyperviscous damping C = γ Σ_band (Δ_h u)² (Δ_h = 5-point Laplacian of the
# extended field, per component, on the material nodes within DISK_BAND cells of the surface); quadratic
# eigenproblem M s² + C s + K = 0 → growth max Re s and the damping of the physical modes.
γd = parse(Float64, get(ENV, "DISK_DAMP", "0"))
if get(ENV, "DISK_MODES", "0") == "1" && γd > 0
    band = parse(Float64, get(ENV, "DISK_BAND", "2.5"))
    CI = CartesianIndices(shape)
    bandPts = [p for p in solidPts if Rc - rad[CI[p]] < band]
    Bi, Bj, Bv = Int[], Int[], Float64[]
    rowR = Ref(0)
    for f in 1:2, p in bandPts
        rowR[] += 1; row = rowR[]; I = CI[p]
        for (o, w) in ((CartesianIndex(0, 0), -4.0), (CartesianIndex(1, 0), 1.0), (CartesianIndex(-1, 0), 1.0),
                       (CartesianIndex(0, 1), 1.0), (CartesianIndex(0, -1), 1.0))
            push!(Bi, row); push!(Bj, LIg[I + o] + (f - 1) * Np); push!(Bv, w)
        end
    end
    B = Matrix(sparse(Bi, Bj, Bv, rowR[], 2Np)) * E               # Laplacian of the extended field
    Kp = (Ad .+ L1 .+ L2)[rowsS, :] * E ./ dt^2; Mp = ((Ad .+ L1) ./ 2)[rowsS, :] * E
    # rows of K, M are test functions; the damping enters as a symmetric form in the reduced unknowns,
    # mapped to rows by M Mu⁻¹ with the lumped mass of each row (row sums of Mp ≈ diagonal mass)
    Cp = γd .* (B' * B)
    n2 = size(Kp, 1)
    Lq = [zeros(n2, n2) I; -(Mp \ Kp) -(Mp \ Cp)]
    s = eigvals(Lq)
    @printf("damping γ = %.3f on %d band nodes (≤ %.1f cells): max Re s = %.3e (growth)\n", γd, length(bandPts), band, maximum(real.(s)))
    phys = [z for z in s if imag(z) > 1e-3 && imag(z) < 1.2]
    sort!(phys, by = imag)
    for k in (1, 2, 5, 10, 20, 40)
        k <= length(phys) && @printf("   mode %2d: ω = %.5f (analytic %.5f), Q = %.0f\n", k, imag(phys[k]), k <= length(ana) ? ana[k] : NaN,
            imag(phys[k]) / max(2abs(real(phys[k])), 1e-30))
    end
end

# DISK_MARCH = T (in Δx/vs): exact (LU) march from a Gaussian initial pulse near the surface; prints the max |u|
# on the material nodes every T/20 (raw, no normalisation).
Tm = parse(Float64, get(ENV, "DISK_MARCH", "0"))
if Tm > 0
    Fm = lu(Ad); CIm = CartesianIndices(shape)
    u0 = zeros(NFd * Np)
    for p in 1:Np
        I = CIm[p]; solid[I] || continue
        r2 = (xs[I[1]] - cx)^2 + (xs[I[2]] - (cz + Rc - 3))^2
        u0[p] = exp(-r2 / 2)                         # u_x pulse 3 cells below the top
    end
    function marchLU(Fm, L1, L2, u0, nst, solidIdx, dt)
        um, uc = copy(u0), copy(u0)
        for k in 1:nst
            un = -(Fm \ (L1 * um .+ L2 * uc))
            um, uc = uc, un
            if k % max(1, nst ÷ 20) == 0 || k == nst
                @printf("   t = %7.1f Δx/vs   max|u| = %.4e\n", k * dt, maximum(abs, uc[solidIdx])); flush(stdout)
                !isfinite(maximum(abs, uc)) && break
            end
        end
    end
    nst = ceil(Int, Tm / dt); solidIdx = [p + (f - 1) * Np for f in 1:NFd for p in 1:Np if solid[CIm[p]]]
    t0m = time()
    marchLU(Fm, sparse(L1), sparse(L2), u0, nst, solidIdx, dt)
    @printf("   march %d steps in %.0f s\n", nst, time() - t0m)
end
