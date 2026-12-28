# Nitsche-OPT for 3-D induction ("3DinductionAPsiFreq"), flat interface z = a (sea over rock).
#
#   -∇·(ν ∇A_i) + m (A_i + ∂_iΨ) = J_i ,   -∇·(m (A + ∇Ψ)) = J₄ ,   m = iω σ (scaled by μ₀ h²)
#
# Each side has its own A, Ψ and its own constant or smooth σ; the volume rows near the interface are the OPT
# cut rows. Interface terms, with [·] = lower - upper, n = +z (out of the lower side) and {·} a weighted mean:
#   - {ν ∂_zA_i}[a_i] - {m (A_z + ∂_zΨ)}[φ]                      consistency (fluxes: groups of the entry itself)
#   - {ν ∂_za_i}[A_i] - {m (a_z + ∂_zφ)}[Ψ]                      symmetry (test side)
#   + γ ν̄ [a_i][A_i] + γ m̄ [φ][Ψ]                              penalty
# Built as in dev/cutCells/boundaryMoments (N. Fuji, Dec 2026): boundary moments in place of volume moments.
# Nothing in src/ changes. cutCellOperators_freq.jl is a copy of src/cutCells/cutCellOperators.jl of the working
# copy intelligent-elgamal-3cf525, which accepts frequency recipes; it is loaded over the module, here only.
const HERE = @__DIR__
!@isdefined(flexopt_root) && (flexopt_root = normpath(joinpath(HERE, "..", "..", "..")))
include(joinpath(flexopt_root, "src", "commonBatchs.jl")); using .commonBatchs
include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
include(joinpath(flexopt_root, "src", "flexOPT.jl")); using .flexOPT
using LinearAlgebra, SparseArrays, StaticArrays, Printf, Symbolics, KernelAbstractions
flexOPT.set_default_form!(:weak)
Base.include(flexOPT, joinpath(HERE, "cutCellOperators_freq.jl"))

# scalar equation a u - ∇·(b ∇u) = f, only to build ∮ W u and ∮ ∂_zW u with the same OPT ingredients
@eval flexOPT function famousEquation(::Val{:eq_3DnitscheScalarFreq})
    @variables a(x,y,z) b(x,y,z) u(x,y,z) f(x,y,z)
    exprs = a*u - ∂x(b*∂x(u)) - ∂y(b*∂y(u)) - ∂z(b*∂z(u))
    ∂, ∂² = usefulPartials((x, y, z))
    return exprs, u, (a, b), f, f, f, (x, y, z), ∂, ∂²
end

function optParameters(eq)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
    Dict{String,Any}("famousEquationType"=>eq, "Δ"=>(1.0,1.0,1.0), "orderBtime"=>1, "orderBspace"=>1,
        "pointsInSpace"=>3, "pointsInTime"=>1, "supplementaryOrder"=>2,
        "taylorInverseMode"=>:hierarchical_constrained, "fieldItpl"=>itpl, "materItpl"=>itpl)
end
volumeRecipe(eq) = myProduceOrLoad(optParameters(eq), "semiSymbolic", "nitscheInduction") do p
    q = Dict{String,Any}(p); pop!(q, "hash_id", nothing); q["recipe_backend"] = KernelAbstractions.CPU()
    makeOPTsemiSymbolic(q)
end
function prepared(rec, models)
    fam = (models=models, modelPoints=size(models[1]), Δ=(1.0,1.0,1.0), modelName="nitscheInduction")
    prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec"=>rec, "modelFam"=>fam,
        "absorbingBoundaries"=>nothing, "maskedRegionInSpace"=>nothing, "representation"=>"matrixfree"))["numOperators"])
end

"Scheme of the interface terms along `axis` (z by default): :flux, :value or :testgrad (see boundaryMoments.jl)."
function interfaceScheme(eq, kind; axis=3)
    p = optParameters(eq); base = flexOPT.CutCellScheme(p); fo = flexOPT
    trial = (orderBtime=1, orderBspace=1, pointsInSpace=3, pointsInTime=1, nuGeometryMode=:middle, nuCentre=nothing,
        exactTaylorTotalDegree=nothing)
    Tμ = fo.TaylorOptions(p["fieldItpl"], 2); Tμᶜ = fo.TaylorOptions(p["materItpl"], 2)
    eqL, _ = fo.famousEquations(eq); groups = fo.weakTermGroups(fo.naturalWeakForm(eqL)); blocks = fo.CutCellBlock[]
    for orders in sort!(collect(keys(groups)))
        o = collect(orders)
        if kind === :flux
            o[axis] >= 1 || continue; o[axis] -= 1
        else
            all(==(0), o) || continue; kind === :testgrad && (o[axis] += 1)
        end
        b, _ = fo._cutCellBlock(merge(eqL, (exprs=Tuple(groups[orders]),)), trial, Tμ, Tμᶜ, SVector(1.0,1.0,1.0),
            :hierarchical_constrained, o)
        push!(blocks, b)
    end
    d = maximum(size(q, 6) - 1 for b in blocks for q in b.spacePieces)
    fo.CutCellScheme(p, blocks, base.rhs, base.pointsShape, base.pointsIndices, base.ν, base.nSpace, max(d, base.maxDegree), false)
end

"All the ingredients that do not depend on the model."
function inductionSchemes()
    eq = "3DinductionAPsiFreq"; sc = "3DnitscheScalarFreq"
    (rec=volumeRecipe(eq), scalar=volumeRecipe(sc), cut=flexOPT.CutCellScheme(optParameters(eq)),
     flux=interfaceScheme(eq, :flux), value=interfaceScheme(sc, :value), testgrad=interfaceScheme(sc, :testgrad))
end

"Rows Dict (row = (node-1) NF + expr) → sparse with rows blocked by field like the columns."
function toSparse(rows, Np, NF)
    I = Int[]; J = Int[]; V = Float64[]
    for (r, es) in rows, (c, v) in es
        p, f = fldmod1(r, NF); push!(I, p + (f-1)*Np); push!(J, c); push!(V, v)
    end
    sparse(I, J, V, NF*Np, NF*Np)
end
byField(A, Np, NF) = A[[(p-1)*NF + f for f in 1:NF for p in 1:Np], :]

"""
Operators of one side (`below`: z < a). `ν`, `m` real arrays on the whole grid, m extended across the interface.
K, M volume (diffusion / conduction), Kf, Mf fluxes ∮ W F_z, V = ∮ W u, Sν, Sm = ∮ (ν or m) ∂_zW u, Vm = ∮ m W u.
"""
function sideOperators(S, a, below, ν, m; volumeRows=true)
    n = size(m); Np = prod(n); z0 = zeros(n); k0 = floor(Int, a) + 1; sa = 2*(a - (k0-1)) - 1
    mom1(k) = isodd(k) ? 0.0 : 1/(k+1)
    bm(p) = c -> c[3] == k0 ? [mom1(i)*mom1(j)*sa^k for i in 0:p, j in 0:p, k in 0:p] : zeros(p+1, p+1, p+1)
    near = CartesianIndices((1:n[1], 1:n[2], max(1,k0-1):min(n[3],k0+2)))
    pK = prepared(S.rec, [ν, z0]); pM = prepared(S.rec, [z0, m]); one3 = ones(n)
    pS = prepared(S.scalar, [one3, z0])
    φ = below ? (p -> p[3] - a) : (p -> a - p[3]); axes3 = ntuple(d -> collect(0.0:n[d]-1), 3)
    geom = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, axes3); maxDegree=S.cut.maxDegree)
    on = [below ? k-1 < a+1 : k-1 > a-1 for i in 1:n[1], j in 1:n[2], k in 1:n[3]][:]     # test functions seeing this side
    far = trues(Np); far[LinearIndices(n)[near][:]] .= false
    keep(NF) = Diagonal(Float64.(repeat(far .& on, NF))); D = Diagonal(Float64.(repeat(on, 4)))
    cr(p, mod) = flexOPT.cutCellRows(S.cut, geom, near, mod, p; side=:minus)
    vol(p, r) = keep(4)*byField(p.A_unknown, Np, 4) + D*toSparse(r.A, Np, 4)
    rK = cr(pK, [ν, z0]); rM = cr(pM, [z0, m])
    R = keep(4)*byField(pK.R_force, Np, 4) + D*toSparse(rK.R, Np, 4)
    br(s, p, mod, NF) = toSparse(flexOPT._cutCellRowsWithMoments(s, bm(s.maxDegree), near, mod, p).A, Np, NF)
    (; K=vol(pK, rK), M=vol(pM, rM), R, D, Kf=br(S.flux, pK, [ν, z0], 4), Mf=br(S.flux, pM, [z0, m], 4),
       V=br(S.value, pS, [one3, z0], 1), Vm=br(S.value, pS, [m, z0], 1),
       Sν=br(S.testgrad, pS, [ν, z0], 1), Sm=br(S.testgrad, pS, [m, z0], 1))
end

"Least-squares extension along z of a field owned by one side to the nodes across the interface: (n3 × owned)."
function extension(n3, a, below; q=2, npts=q+1, reach=3)
    own = [below ? k-1 <= a : k-1 > a for k in 1:n3]; idx = findall(own); E = zeros(n3, length(idx))
    for (c, k) in enumerate(idx); E[k, c] = 1; end
    for k in 1:n3
        (own[k] || abs(k-1-a) > reach) && continue
        near = sort(eachindex(idx); by=c -> abs(idx[c]-1-a))[1:npts]
        r = [(k-1-a)^e for e in 0:q]' * pinv([(idx[c]-1-a)^e for c in near, e in 0:q]); E[k, near] = r
    end
    sparse(E), idx
end

"""
Extension of Ψ that follows A_z: (Ψ + ∫A_z) is extended with degree q, then ∫A_z is removed, with A_z the polynomial of
its own extension. So A_z + ∂_zΨ keeps the size of the current across the interface. Returns the part on A_z (n3 × owned).
"""
function extensionGradient(n3, a, below; q=2, reach=3)
    E, idx = extension(n3, a, below; q, reach); near = sort(eachindex(idx); by=c -> abs(idx[c]-1-a))[1:q+1]
    F = pinv([(idx[c]-1-a)^e for c in near, e in 0:q]); prim(t) = [t^(e+1)/(e+1) for e in 0:q]'*F        # ∫_a A_z on the owned nodes
    G = zeros(n3, length(idx))
    for k in 1:n3
        (k in idx || abs(k-1-a) > reach) && continue
        G[k, near] .-= vec(prim(k-1-a)); for c in near; G[k, near] .+= E[k, c] .* vec(prim(idx[c]-1-a)); end
    end
    sparse(G)
end

"""
    matchGradient(M, n; degree=3)

Make every row of a conduction operator see A_d and ∂_dΨ in the same way. In m (A + ∇Ψ) the two parts can be much
larger than their sum (in the sea), but the OPT rows read them with different O(h²) errors, which are then amplified.
Each row gets, on the column of A_d, a correction over 5 nodes along axis d (least norm) such that
row·[A_d = t^p] = row·[Ψ = t^(p+1)/(p+1)] for p = 0..degree, t = distance to the node of the row. Linear in σ.
"""
function matchGradient(M, n; degree=3)
    Np = prod(n); CI = CartesianIndices(n); LI = LinearIndices(n); Mt = sparse(M')            # columns of Mt = rows of M
    I = Int[]; J = Int[]; V = Float64[]; rv = rowvals(Mt); nz = nonzeros(Mt); δ = zeros(degree+1)
    inv5 = Dict(o => pinv([Float64(t)^p for p in 0:degree, t in o-2:o+2]) for o in -2:2)
    for r in 1:size(M, 1), d in 1:3
        isempty(nzrange(Mt, r)) && continue
        G = CI[mod1(r, Np)]; fill!(δ, 0.0); scale = 0.0
        for q in nzrange(Mt, r)
            f, p0 = fldmod1(rv[q], Np); (f == 4 || f == d) || continue
            t = Float64(CI[p0][d] - G[d]); scale = max(scale, abs(nz[q]))
            for p in 0:degree; δ[p+1] += f == 4 ? nz[q]*t^(p+1)/(p+1) : -nz[q]*t^p; end
        end
        maximum(abs, δ) <= 1e-13*scale && continue
        o = clamp(G[d], 3, n[d]-2) - G[d]; e = inv5[o]*δ
        for (c, t) in enumerate(o-2:o+2)
            H = CartesianIndex(ntuple(q -> q == d ? G[q]+t : G[q], 3)); push!(I, r); push!(J, (d-1)*Np + LI[H]); push!(V, e[c])
        end
    end
    M + sparse(I, J, V, size(M)...)
end

"""
    nitscheInduction(S, n, a, σlow, σup; γ, weights, q)

Matrices of K + iω… split as `K + im*M` (both real) on the owned unknowns [side below; side above], each side
blocked by field. σlow, σup: numbers or arrays (already times ω μ₀ h²). `weights` = :harmonic (flux read mostly on
the resistive side, penalty on the harmonic mean of σ) or :half (1/2, 1/2, penalty on the largest σ, as in bar1D.jl). `matched`: see matchGradient.
"""
function nitscheInduction(S, n, a, σlow, σup; γ=10.0, weights=:harmonic, q=2, npts=q+1, qΨ=q, qtest=q, follow=true, matched=true)
    ar(s) = s isa Number ? fill(Float64(s), n) : s
    ν = ones(n); m1, m2 = ar(σlow), ar(σup); Np = prod(n); nh = n[1]*n[2]
    L = sideOperators(S, a, true, ν, m1); U = sideOperators(S, a, false, ν, m2)
    matched && (L = merge(L, (M=matchGradient(L.M, n), Mf=matchGradient(L.Mf, n))); U = merge(U, (M=matchGradient(U.M, n), Mf=matchGradient(U.Mf, n))))
    r1, r2 = sum(m1)/Np, sum(m2)/Np
    w1, w2, mbar = weights === :harmonic ? (r2/(r1+r2), r1/(r1+r2), 2r1*r2/(r1+r2)) : (0.5, 0.5, max(r1, r2))
    e(i, j) = sparse([i], [j], [1.0], 4, 4); IA = e(1,1)+e(2,2)+e(3,3); IΨ = e(4,4)
    PA = γ .* kron(IA, L.V); PΨ = γ*mbar .* kron(IΨ, L.V)
    Ssym(o, w, isK) = isK ? w .* kron(IA, o.Sν) : w .* (kron(IΨ, o.Sm) + kron(e(3,4), o.Vm))
    # rows of the lower side: φ jump +1 ; rows of the upper side: jump -1
    full(isK) = begin
        fl(o) = isK ? o.Kf : o.Mf; v(o) = isK ? o.K : o.M; P = isK ? PA : PΨ
        wa, wb = isK ? (0.5, 0.5) : (w1, w2)
        [L.D*(v(L) - wa*fl(L) - Ssym(L, wa, isK) + P)   L.D*(-wb*fl(U) + Ssym(L, wa, isK) - P);
         U.D*(wa*fl(L) - Ssym(U, wb, isK) - P)          U.D*(v(U) + wb*fl(U) + Ssym(U, wb, isK) + P)]
    end
    E1, i1 = extension(n[3], a, true; q, npts); E2, i2 = extension(n[3], a, false; q, npts)
    P1, P2 = extension(n[3], a, true; q=qΨ)[1], extension(n[3], a, false; q=qΨ)[1]              # Ψ: its own degree
    T1, T2 = extension(n[3], a, true; q=qtest)[1], extension(n[3], a, false; q=qtest)[1]        # test side
    Ih = sparse(1.0I, nh, nh); e43 = sparse([4], [3], [1.0], 4, 4); eA = IA; eΨ = IΨ
    X(E, P, G) = kron(eA, kron(E, Ih)) + kron(eΨ, kron(P, Ih)) + kron(e43, kron(G, Ih)); f0 = follow ? 1.0 : 0.0
    E = blockdiag(X(E1, P1, f0*extensionGradient(n[3], a, true; q=qΨ)), X(E2, P2, f0*extensionGradient(n[3], a, false; q=qΨ)))
    T = blockdiag(X(T1, T1, 0T1), X(T2, T2, 0T2)); FK, FM = full(true), full(false)
    (; K=T'*FK*E, M=T'*FM*E, R=T'*blockdiag(L.R, U.R), FK, FM, E, T, E1, E2, i1, i2, n, a, ν, m1, m2)
end
