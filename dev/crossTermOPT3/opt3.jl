# dev/crossTermOPT3/opt3.jl   (Claude-authored, Jan 2027; src/ is only read)
#
# Plain OPT3 operator of flexOPT on a small periodic grid, as sparse matrices K, M (per unit volume) and G (weights of the force):
#   time domain  (1, -2, 1)/Δt² on M u + (1/12, 10/12, 1/12) on K u = the same weights on G f;   frequency  (K - ω² M) u = G f.
using flexOPT, KernelAbstractions, SparseArrays, LinearAlgebra, Serialization, SHA
flexOPT.commonBatchs.CACHE_ENABLED[] = false      # never an old recipe from data/
flexOPT.set_default_form!(:weak)

const EQUATION = Dict(2 => "2DelasticPSVTimeIsoHetero", 3 => "3DelasticTimeIsoHetero")

"""
    opt3Recipe(h; inverse, supplementary, dt)

Recipe of src/ for the spacings h, as a list of (equation i, field k, node o, time t, material mat, its node q, weight w).
Kept in outputs/, under a name that changes with the options and with the code of src/motorsOPT and src/compactSymbolicFunctions.
K and M depend on the time step dt only with supplementary orders, which mix x and t.
"""
function opt3Recipe(h; inverse=:hierarchical_constrained, supplementary=0, dt=1.0)
    src = joinpath(@__DIR__, "..", "..", "src")
    files = sort([joinpath(src, d, f) for d in ("motorsOPT", "compactSymbolicFunctions") for f in readdir(joinpath(src, d)) if endswith(f, ".jl")])
    key = bytes2hex(sha1(string(h, inverse, supplementary, dt == 1 ? "" : dt) * join(read.(files, String))))[1:12]
    file = joinpath(mkpath(joinpath(@__DIR__, "outputs")), "recipe_$(length(h))D_v2_$key.bin")
    isfile(file) && return deserialize(file)
    r = buildRecipe(Float64.(h), inverse, supplementary, dt); serialize(file, r)
    return r
end
function buildRecipe(h::NTuple{D}, inverse, supplementary, dt) where {D}
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1.0, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}("famousEquationType" => EQUATION[D], "Δ" => (h..., dt),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => supplementary,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle, "variationalForm" => :weak,
        "taylorInverseMode" => inverse, "recipe_backend" => KernelAbstractions.CPU())
    r = cd(() -> redirect_stdout(() -> flexOPT.makeOPTsemiSymbolic(p)["recette"], devnull), mktempdir())      # src/ writes a report below pwd()
    nodes = vec(r.nodes[1]); centre = nodes[r.centresIndices[1]]
    offset = [Tuple(Int.(n - centre)) for n in nodes]
    A = flexOPT._compile_coefficient_recipes(r.lhs.Ajiννᶜ); Γ = flexOPT._compile_coefficient_recipes(r.rhs.Γjiννᶜ)
    where_ = Dict(r.lhs.varM[v, j] => (v, offset[j][1:D]) for v in axes(r.lhs.varM, 1), j in eachindex(offset))
    lhs = NamedTuple[]; rhs = NamedTuple[]
    value(c) = c isa flexOPT.AffineCoefficientRecipe ? c.constant + sum(c.weights; init=0.0) : isempty(c.vars) ? c.constant : c.f(ones(length(c.vars)))
    for (j, o) in pairs(offset), k in 1:D, i in 1:D
        c = A[j, k, i, 1]
        c isa flexOPT.AffineCoefficientRecipe || error("affine recipe expected, got $(typeof(c))")
        abs(c.constant) < 1e-12 || error("coefficient without material")
        for (w, v) in zip(c.weights, c.vars)
            push!(lhs, (; i, k, o=o[1:D], t=o[end], mat=where_[v][1], q=where_[v][2], w=Float64(real(w))))
        end
        g = Float64(real(value(Γ[j, k, i, 1]))); g == 0 || push!(rhs, (; i, k, o=o[1:D], t=o[end], w=g))
    end
    return (; lhs, rhs, total=sum(e.w for e in rhs if e.i == 1), dt)
end

"Terms of the recipe as typed tuples: time levels gathered into the weights of K and of M, round-off dropped."
function gather(recipe, D)
    terms = Dict{Tuple{Int,Int,NTuple{D,Int},Int,NTuple{D,Int}},Vector{Float64}}()
    for e in recipe.lhs
        w = get!(() -> zeros(3), terms, (e.i, e.k, e.o, e.mat, e.q)); w[e.t+2] += e.w / recipe.total
    end
    big = maximum(w -> maximum(abs, w), values(terms)); K, M = (Tuple{Int,Int,NTuple{D,Int},Int,NTuple{D,Int},Float64}[] for _ in 1:2)
    for (key, w) in terms
        k = sum(w); m = w[3] - k / 12                                            # levels: K/12 + M/Δt², 10K/12 - 2M/Δt², K/12 + M/Δt²
        abs(w[1] - w[3]) + abs(w[2] - (10k / 12 - 2m)) < 1e-9 * big || error("the recipe is not (1,-2,1) M + (1,10,1)/12 K")
        abs(k) > 1e-13 * big && push!(K, (key..., k)); abs(m) > 1e-13 * big && push!(M, (key..., recipe.dt^2 * m))
    end
    return K, M, [(e.i, e.k, e.o, 0, e.o, e.w / recipe.total) for e in recipe.rhs]
end

function assemble(terms, mats, n::NTuple{D,Int}) where {D}
    L = LinearIndices(n); N = D * prod(n); I, J, V = Int[], Int[], Float64[]; block = zeros(D, D, ntuple(_ -> 3, D)...)
    at(c, o) = L[CartesianIndex(ntuple(a -> mod1(c[a] + o[a], n[a]), D))]
    for c in CartesianIndices(n)
        fill!(block, 0)
        for (i, k, o, mat, q, w) in terms; block[i, k, (o .+ 2)...] += mat == 0 ? w : w * mats[mat][at(c, q)]; end
        for b in CartesianIndices(block)
            v = block[b]; v == 0 && continue
            push!(I, D * (L[c] - 1) + b[1]); push!(J, D * (at(c, ntuple(a -> b[a+2] - 2, D)) - 1) + b[2]); push!(V, v)
        end
    end
    return sparse(I, J, V, N, N)
end

"K, M, G on the periodic grid of the arrays (ρ, λ, μ); `spacing`: side of the cells when the recipe was built for Δ = 1."
function opt3Matrices(recipe, mats::NTuple{3,Array{Float64,D}}; spacing=1.0) where {D}
    K, M, G = gather(recipe, D); n = size(mats[1])
    return (; K=assemble(K, mats, n) / spacing^2, M=assemble(M, mats, n), G=assemble(G, mats, n))
end
