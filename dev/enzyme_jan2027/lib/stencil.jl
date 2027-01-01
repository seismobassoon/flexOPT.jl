# Numerical tables of a static OPT recipe (-∇·(κ∇u) = f), read from the affine coefficients: no Symbolics at run time.
#   row i:  Σ_t w[t] κ[i + offsets[m[t]]] u[i + offsets[j[t]]] = Σ_j Γ[j] f[i + offsets[j]]       (grid Δ = 1)
using flexOPT, KernelAbstractions

struct PoissonTables{D}
    offsets::Vector{NTuple{D,Int}}
    m::Vector{Int}; j::Vector{Int}; w::Vector{Float64}
    Γ::Vector{Float64}
end

function poissonParameters(D; points=3)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(points - 1) / 2, offsetTime=0.0, YorderBspace=-1, YorderBtime=-1)
    return Dict{String,Any}("famousEquationType" => "$(D)DpoissonStaticHetero", "Δ" => ntuple(_ -> 1.0, D), "orderBtime" => 0,
        "orderBspace" => 1, "pointsInSpace" => points, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle, "taylorInverseMode" => :hierarchical_constrained,
        "recipe_backend" => KernelAbstractions.CPU(), "variationalForm" => :weak)
end

function poissonTables(D; points=3)
    p = poissonParameters(D; points)
    r = redirect_stdout(() -> makeOPTsemiSymbolic(p)["recette"], devnull)
    nodes = vec(r.nodes[1]); centre = nodes[r.centresIndices[1]]
    offsets = [ntuple(d -> Int(n[d] - centre[d]), D) for n in nodes]
    nodeOf = Dict(flexOPT.Symbolics.value(r.lhs.varM[1, x][]) => x for x in reverse(eachindex(nodes)))
    m = Int[]; j = Int[]; w = Float64[]
    for x in eachindex(nodes)
        a = flexOPT._compile_coefficient_recipe(r.lhs.Ajiννᶜ[x, 1, 1, 1])
        for (v, c) in zip(a.vars, a.weights)
            push!(m, nodeOf[v]); push!(j, x); push!(w, c)
        end
    end
    Γ = [(c = flexOPT._compile_coefficient_recipe(r.rhs.Γjiννᶜ[x, 1, 1, 1]); c.constant + sum(c.weights; init=0.0)) for x in eachindex(nodes)]
    return PoissonTables{D}(offsets, m, j, w, Γ)
end
