# src/motorsOPT/famousProblems.jl -- problems composed of gallery entries (28 Dec 2026, Claude-authored; step B4 of the
# famousEquations reorganisation, N. Fuji's OK of 28 Dec 2026; checked in dev/famousReorg_dec2026). Included inside module
# flexOPT after famousEquations.jl, famousBoundaryConditions.jl, cutCells and fluidSolid/fluidSolidCut.jl.
#
# A PROBLEM composes gallery entries: domains (entry + region + materials), interfaces (a famousBoundaryConditions
# name + a method: :nitsche the standard for every interface since 21 Dec 2026, :welded, :essential), boundaries
# (:ghost = σ·n = 0 ghosts, GhostFit band 5, the standard for free surfaces; :pin; :sponge; :image; :bloch), a source,
# and the numerical parameters (ω, l, m, k) with their couplings. Rules R1–R4 of famousEquations.jl: ω, l, m, k never
# enter a recipe symbolically; they fill material and interface fields (problemMassFields) or couple blocks
# (assembleCoupled).

"one region with its own field and its own gallery entry"
Base.@kwdef struct ProblemDomain
    name::Symbol
    equation::String                     # famousEquations name
    region::Any = nothing                # CutLevelSet, Bool mask, (rmin, rmax) in 1-D, or nothing (whole box)
    materials::Dict{Symbol,Any} = Dict{Symbol,Any}()   # physical materials (ρ, λ, μ, κ, γ, Q...) by name
end

"interface between two domains"
Base.@kwdef struct ProblemInterface
    between::Tuple{Symbol,Symbol}
    condition::String                    # famousBoundaryConditions name
    method::Symbol = :nitsche            # :nitsche | :welded | :essential (1-D shared node)
    penalty::Any = nothing               # Nitsche γ (nothing: 10, the value of the 1-D and 2.5-D tests)
end

"outer boundary of one domain"
Base.@kwdef struct ProblemBoundary
    domain::Symbol
    condition::String                    # famousBoundaryConditions name, or "" for :sponge / :bloch / :natural
    method::Symbol = :ghost              # :ghost (GhostFit band 5) | :pin | :sponge | :image | :bloch | :natural
    options::NamedTuple = (;)
end

"""
    ProblemParameter(name, values, role)

A numerical parameter of the problem: `:ω` (role `:mass`, fills the mass fields), `:l` / `:m` (role `:geometry`,
fills Λ terms or is the 2.5-D order), `:k` (role `:wavenumber`, k²σ or the 2.5-D Cartesian wavenumber).
"""
Base.@kwdef struct ProblemParameter
    name::Symbol
    values::AbstractVector
    role::Symbol
end

"""
    ParameterCoupling(parameters, kind, block, reach)

When the values of a parameter are NOT independent (N. Fuji, 28 Dec 2026: lateral heterogeneity couples l and m,
rotation couples m and l ± 1, a time-varying or nonlinear medium couples ω and ω′, a periodic medium couples k and
k + G), the problem is one block system  A = blockdiag(A_p) + Σ_{p≠q} C_pq. `block(p, q)` returns the sparse coupling
from the unknowns of value q into the rows of value p (or nothing); `reach` truncates |p − q| (index distance).
"""
Base.@kwdef struct ParameterCoupling
    parameters::Tuple{Vararg{Symbol}}
    kind::Symbol                         # :rotation | :lateralHeterogeneity | :timeVariation | :bloch | :custom
    block::Function
    reach::Int = 1
end

Base.@kwdef struct FamousProblem
    name::String
    domainKind::Symbol                   # :time | :freq | :static
    domains::Vector{ProblemDomain}
    interfaces::Vector{ProblemInterface} = ProblemInterface[]
    boundaries::Vector{ProblemBoundary} = ProblemBoundary[]
    source::Any = nothing                # (domain, kind = :force | :moment | :pressure, position, time function)
    parameters::Vector{ProblemParameter} = ProblemParameter[]
    couplings::Vector{ParameterCoupling} = ParameterCoupling[]
    defaults::NamedTuple = (scheme = :OPT3, solver = :auto, device = :auto)
end

# ---------------------------------------------------------------------------------------------------------------
# gallery
# ---------------------------------------------------------------------------------------------------------------
"""
    famousProblems(name; kw...) -> FamousProblem

Gallery of coupled problems, as famousEquations is the gallery of entries. Keywords override materials, positions,
parameter values. The list is in `famousProblemNames()`.
"""
famousProblems(name::AbstractString; kw...) = famousProblem(Val(Symbol("pb_" * name)); kw...)
famousProblemNames() = sort([String(T.parameters[1])[4:end] for m in methods(famousProblem)
    for T in (m.sig.parameters[2],) if T isa DataType && T <: Val && !isempty(T.parameters)])

dom(name, eq; region = nothing, materials...) = ProblemDomain(name = name, equation = eq, region = region,
    materials = Dict{Symbol,Any}(materials))

function famousProblem(::Val{:pb_1DelasticBarTwoLayers}; a = 19.37, bA = 1.0, ρA = 1.0, bB = 3.0, ρB = 1.5,
        ω = [2π / 16], γ = 10.0)
    # the 1-D test of Nitsche-OPT (dev/cutCells/boundaryMoments/bar1D.jl): two welded layers, OPT5
    FamousProblem(name = "1DelasticBarTwoLayers", domainKind = :freq,
        domains = [dom(:A, "1DelasticSHFreqHetero"; region = (-Inf, a), ρ = ρA, μ = bA),
                   dom(:B, "1DelasticSHFreqHetero"; region = (a, Inf), ρ = ρB, μ = bB)],
        interfaces = [ProblemInterface(between = (:A, :B), condition = "solidSolidWelded1D", method = :nitsche, penalty = γ)],
        boundaries = [ProblemBoundary(domain = :A, condition = "", method = :pin), ProblemBoundary(domain = :B, condition = "", method = :pin)],
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)],
        defaults = (scheme = :OPT5, solver = :lu, device = :cpu))
end

function famousProblem(::Val{:pb_2DfluidSolidUPFreq}; ω = Float64[], kw...)
    FamousProblem(name = "2DfluidSolidUPFreq", domainKind = :freq,
        domains = [dom(:fluid, "2DacousticFreqHetero"), dom(:solid, "2DelasticPSVFreqIsoHetero")],
        interfaces = [ProblemInterface(between = (:solid, :fluid), condition = "fluidSolidUPFreq2D_m")],
        boundaries = [ProblemBoundary(domain = :solid, condition = "elasticTractionFree2D", method = :ghost)],
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_2DoceanColumnUP}; ω = Float64[], p = 0.06)
    FamousProblem(name = "2DoceanColumnUP", domainKind = :freq,
        domains = [dom(:water, "2DacousticFreqHetero"), dom(:crust, "2DelasticPSVFreqIsoHetero")],
        interfaces = [ProblemInterface(between = (:crust, :water), condition = "fluidSolidUPFreq2D_m")],
        boundaries = [ProblemBoundary(domain = :water, condition = "pressureRelease2D", method = :ghost),
                      ProblemBoundary(domain = :crust, condition = "", method = :bloch, options = (slowness = p,)),
                      ProblemBoundary(domain = :water, condition = "", method = :bloch, options = (slowness = p,))],
        source = (domain = :crust, kind = :planeWave, slowness = p),
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_2DoceanMassLoad}; ω = Float64[], h = 4000.0, ρw = 1020.0)
    FamousProblem(name = "2DoceanMassLoad", domainKind = :freq,
        domains = [dom(:crust, "2DelasticPSVFreqIsoHetero")],
        boundaries = [ProblemBoundary(domain = :crust, condition = "oceanMassLoadFreq2D_m", method = :ghost,
            options = (h = h, ρw = ρw))],                   # mwh = −ω² ρw h filled by problemMassFields (R3)
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_2DfluteUP}; ω = Float64[])
    FamousProblem(name = "2DfluteUP", domainKind = :freq,
        domains = [dom(:air, "2DacousticFreqHetero"), dom(:silver, "2DelasticPSVFreqIsoHetero")],
        interfaces = [ProblemInterface(between = (:silver, :air), condition = "fluidSolidUPFreq2D_m")],
        boundaries = [ProblemBoundary(domain = :air, condition = "acousticRigid2D", method = :ghost, options = (where = (:axis, :cork),)),
                      ProblemBoundary(domain = :air, condition = "pressureRelease2D", method = :ghost, options = (where = (:holes, :foot),)),
                      ProblemBoundary(domain = :silver, condition = "elasticTractionFree2D", method = :ghost)],
        source = (domain = :air, kind = :pressure),
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_3DjapanTrenchUP}; ω = Float64[])
    FamousProblem(name = "3DjapanTrenchUP", domainKind = :freq,
        domains = [dom(:water, "3DacousticFreqHetero"), dom(:rock, "3DelasticFreqIsoHetero")],
        interfaces = [ProblemInterface(between = (:rock, :water), condition = "fluidSolidUPFreq3D_m")],   # 3-D BC: to add
        boundaries = [ProblemBoundary(domain = :water, condition = "pressureRelease3D", method = :ghost),
                      ProblemBoundary(domain = :rock, condition = "", method = :sponge)],
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_2p5DsphereSolidFluid}; m = [0, 1, 2], ω = Float64[], domainKind = :time)
    # figure B: mantle + crust, outer core, inner core; CMB and ICB Nitsche; ghosts at the surface; signed axis rows
    sol = domainKind === :time ? "2p5DsphericalViscoelasticTimeIsoHeteroMomentTensor_m" : "2p5DsphericalAnelasticFreqIsoHeteroMomentTensor_m"
    flu = domainKind === :time ? "2p5DsphericalAcousticTimeHetero_m" : "2p5DsphericalAcousticFreqHetero_m"
    FamousProblem(name = "2p5DsphereSolidFluid", domainKind = domainKind,
        # one entry per azimuthal order: the names below are those of the first m; the others are "…_m<m>" (m is a
        # :geometry parameter, independent values unless a coupling is declared)
        domains = [dom(:mantle, sol * string(first(m))), dom(:outerCore, flu * string(first(m))), dom(:innerCore, sol * string(first(m)))],
        interfaces = [ProblemInterface(between = (:mantle, :outerCore), condition = "fluidSolidUChi2D"),
                      ProblemInterface(between = (:innerCore, :outerCore), condition = "fluidSolidUChi2D")],
        boundaries = [ProblemBoundary(domain = :mantle, condition = "elasticTractionFree2D", method = :ghost),
                      ProblemBoundary(domain = :mantle, condition = "", method = :natural, options = (axis = :signedRows,))],
        source = (domain = :mantle, kind = :moment),
        parameters = [ProblemParameter(name = :m, values = m, role = :geometry),
                      ProblemParameter(name = :ω, values = ω, role = :mass)],
        defaults = (scheme = :OPT5, solver = :auto, device = :auto))
end

function famousProblem(::Val{:pb_1DsphereSolidFluid}; l = 0:2000, ω = Float64[], wave = :PSV)
    sol = wave === :SH ? "1DsphericalElasticSHFreqTIHetero" : "1DsphericalElasticPSVFreqTIHetero"
    doms = wave === :SH ? [dom(:mantle, sol)] :
        [dom(:mantle, sol), dom(:outerCore, "1DsphericalAcousticFreqHetero"), dom(:innerCore, sol)]
    ifs = wave === :SH ? ProblemInterface[] :
        [ProblemInterface(between = (:mantle, :outerCore), condition = "fluidSolidQ1D", method = :essential),
         ProblemInterface(between = (:innerCore, :outerCore), condition = "fluidSolidQ1D", method = :essential)]
    FamousProblem(name = "1DsphereSolidFluid", domainKind = :freq, domains = doms, interfaces = ifs,
        boundaries = [ProblemBoundary(domain = :mantle, condition = "", method = :natural)],
        source = (domain = :mantle, kind = :moment),
        parameters = [ProblemParameter(name = :l, values = collect(l), role = :geometry),
                      ProblemParameter(name = :ω, values = ω, role = :mass)],
        defaults = (scheme = :OPT5, solver = :banded, device = :cpu))
end

function famousProblem(::Val{:pb_1DsphereSelfGravity}; l = 0:300, ω = Float64[])
    FamousProblem(name = "1DsphereSelfGravity", domainKind = :freq,
        domains = [dom(:earth, "1DsphericalElasticPSVFreqIsoSelfGravityHetero")],   # entry: step A5
        boundaries = [ProblemBoundary(domain = :earth, condition = "", method = :natural, options = (potential = :decayingExterior,))],
        source = (domain = :earth, kind = :moment),
        parameters = [ProblemParameter(name = :l, values = collect(l), role = :geometry),
                      ProblemParameter(name = :ω, values = ω, role = :mass)],
        defaults = (scheme = :OPT5, solver = :lu, device = :cpu))
end

function famousProblem(::Val{:pb_2DselfGravityHalfspace}; ω = Float64[])
    FamousProblem(name = "2DselfGravityHalfspace", domainKind = :freq,
        domains = [dom(:ground, "2DelasticPSVFreqIsoSelfGravityHetero"), dom(:air, "2DelasticPSVFreqIsoSelfGravityHetero")],
        interfaces = [ProblemInterface(between = (:ground, :air), condition = "selfGravityInterface2D")],
        boundaries = [ProblemBoundary(domain = :ground, condition = "elasticTractionFree2D", method = :ghost)],
        source = (domain = :ground, kind = :moment),
        parameters = [ProblemParameter(name = :ω, values = ω, role = :mass)])
end

function famousProblem(::Val{:pb_1DrotatingSphereModes}; l = 1:10, m = -10:10, Ω = 7.292e-5, ω = Float64[])
    # coupled parameters (decision 5): Coriolis 2iωρΩ×u couples m and l ± 1; first test (later): mode splitting of a
    # homogeneous sphere against Dahlen (1968). The coupling block is filled numerically (no ω, l, m in a recipe).
    FamousProblem(name = "1DrotatingSphereModes", domainKind = :freq,
        domains = [dom(:earth, "1DsphericalElasticPSVFreqTIHetero")],
        boundaries = [ProblemBoundary(domain = :earth, condition = "", method = :natural)],
        parameters = [ProblemParameter(name = :l, values = collect(l), role = :geometry),
                      ProblemParameter(name = :m, values = collect(m), role = :geometry),
                      ProblemParameter(name = :ω, values = ω, role = :mass)],
        couplings = [ParameterCoupling(parameters = (:l, :m), kind = :rotation,
            block = (p, q) -> nothing, reach = 1)],        # Gaunt / Coriolis blocks: to write (dev test first)
        defaults = (scheme = :OPT5, solver = :lu, device = :cpu))
end

# ---------------------------------------------------------------------------------------------------------------
# R1 / R3: numerical fields from ω (and l, k)
# ---------------------------------------------------------------------------------------------------------------
"""
    problemMassFields(entryName, materials, ω) -> Dict{Symbol,Any}

The mass fields of a frequency entry from the physical materials (R1): ρω² = −ω²ρ + iωργ, εω² = −ω²ε + iωσ,
ω²κ⁻¹ = −ω²/κ, ρω²r² = −ω²ρr², κω²r² = −ω²r²/λ, as = −ω² s/κ (2.5-D acoustic), ms = −ω² s ρ (2.5-D solid),
mwh = −ω²ρ_w h, ρfω² = −ω²ρ_f (interface fields, R3). Arrays or scalars; the other materials are passed through.
"""
function problemMassFields(materials::AbstractDict, ω)
    M = Dict{Symbol,Any}(materials)
    g(k) = get(M, k, nothing)
    ρ = g(:ρ); γd = something(g(:γ), 0.0)
    ρ === nothing || (M[:ρω²] = iszero(γd) ? (@. -ω^2 * ρ) : (@. -ω^2 * ρ + im * ω * ρ * γd))   # real without damping
    (g(:ε) !== nothing) && (M[:εω²] = @. -ω^2 * $(g(:ε)) + im * ω * $(something(g(:σ), 0.0)))
    (g(:κ) !== nothing) && (M[:ω²κ⁻¹] = @. -ω^2 / $(g(:κ)))
    (g(:ρr²) !== nothing) && (M[:ρω²r²] = @. -ω^2 * $(g(:ρr²)))
    (g(:r²λ⁻¹) !== nothing) && (M[:κω²r²] = @. -ω^2 * $(g(:r²λ⁻¹)))
    (g(:sκ⁻¹) !== nothing) && (M[:as] = @. -ω^2 * $(g(:sκ⁻¹)))
    (g(:sρ) !== nothing) && (M[:ms] = @. -ω^2 * $(g(:sρ)))
    (g(:ρw) !== nothing && g(:h) !== nothing) && (M[:mwh] = @. -ω^2 * $(g(:ρw)) * $(g(:h)))
    (g(:ρf) !== nothing) && (M[:ρfω²] = @. -ω^2 * $(g(:ρf)))
    return M
end
problemMassFields(d::ProblemDomain, ω) = problemMassFields(d.materials, ω)

# ---------------------------------------------------------------------------------------------------------------
# coupled parameters
# ---------------------------------------------------------------------------------------------------------------
"""
    assembleCoupled(blocks, coupling::ParameterCoupling) -> (A, offsets)

`blocks` = vector of the uncoupled operators A_p (one per value of the coupled parameters, in order);
A = blockdiag(A_p) + Σ_{0 < |p−q| ≤ reach} C_pq with C_pq = coupling.block(p, q) (nothing = no coupling).
"""
function assembleCoupled(blocks::AbstractVector, coupling::ParameterCoupling)
    n = size.(blocks, 1); off = cumsum(vcat(0, n)); N = off[end]
    A = blockdiag(sparse.(blocks)...)
    I, J, V = Int[], Int[], ComplexF64[]
    for p in eachindex(blocks), q in eachindex(blocks)
        (p == q || abs(p - q) > coupling.reach) && continue
        C = coupling.block(p, q); C === nothing && continue
        Ci, Cj, Cv = findnz(sparse(C))
        append!(I, Ci .+ off[p]); append!(J, Cj .+ off[q]); append!(V, Cv)
    end
    return A + sparse(I, J, V, N, N), off
end

# ---------------------------------------------------------------------------------------------------------------
# assembly (first version: the 1-D welded Nitsche problem; the 2-D/2.5-D problems call the existing paths)
# ---------------------------------------------------------------------------------------------------------------
"""
    describeProblem(P) -> String

Text of the problem for the appendix: per domain the entry name and its PDE (the `# PDE:` comment of the entry is not
available at run time, so the symbolic expressions are printed), interfaces and boundaries with their methods.
"""
function describeProblem(P::FamousProblem)
    io = IOBuffer()
    println(io, "Problem $(P.name) ($(P.domainKind) domain)")
    for d in P.domains
        e = try
            ch, _ = famousEquations(d.equation); string(ch.exprs)
        catch err
            "(entry not available: $(first(sprint(showerror, err), 80)))"
        end
        println(io, "  domain $(d.name): entry $(d.equation): $e")
    end
    for i in P.interfaces
        println(io, "  interface $(i.between[1]) | $(i.between[2]): $(i.condition), $(i.method)",
            i.penalty === nothing ? "" : " (γ = $(i.penalty))")
    end
    for b in P.boundaries
        println(io, "  boundary of $(b.domain): ", isempty(b.condition) ? "" : b.condition * ", ", b.method,
            isempty(b.options) ? "" : " $(b.options)")
    end
    for p in P.parameters
        println(io, "  parameter $(p.name) ($(p.role)): $(length(p.values)) value(s)")
    end
    for c in P.couplings
        println(io, "  coupling of $(c.parameters) by $(c.kind), reach $(c.reach)")
    end
    return String(take!(io))
end

# ---------------------------------------------------------------------------------------------------------------
# assembleProblem, 1-D (28 Dec 2026): two domains on a uniform grid x = 0, 1, …, n−1 (Δ = 1), one interface at
# x = a with Nitsche-OPT (welded: consistency + symmetric term + penalty γ b̄ V; nitscheWeldedBlocks), each domain's
# field extended across Γ by a least-squares polynomial of degree q (the ghost values of the cut cells).
# The same construction as dev/cutCells/boundaryMoments/bar1D.jl, now driven by the problem: entries, materials and
# ω come from P. The 2-D / 2.5-D problems still go through their existing paths.
# ---------------------------------------------------------------------------------------------------------------
_assemblyItp = (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
"recipe parameters of a 1-D scheme (:OPT5 or :OPT3), weak form, CPU"
function problemRecipeParameters(eq::AbstractString, scheme::Symbol)
    np, off = scheme === :OPT5 ? (5, 2.0) : scheme === :OPT3 ? (3, 1.0) : error("scheme $scheme")
    itp = merge(_assemblyItp, (offsetSpace = off, YorderBtime = scheme === :OPT5 ? 1 : -1))
    Dict{String,Any}("famousEquationType" => eq, "Δ" => (1.0,), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => np, "pointsInTime" => scheme === :OPT5 ? 1 : 3, "supplementaryOrder" => 2,
        "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => itp, "materItpl" => itp, "recipe_backend" => :cpu)
end

"material arrays of `d` in the order of the entry's vars (mass fields from problemMassFields, R1)"
function problemModels(d::ProblemDomain, ω, n)
    _, _, vars = famousEquation(Val(Symbol("eq_" * d.equation)))
    M = problemMassFields(d, ω)
    out = Any[]
    for v in (vars isa Tuple ? vars : (vars,))
        u = Symbolics.unwrap(v)
        nm = Symbol(Symbolics.iscall(u) ? nameof(Symbolics.operation(u)) : nameof(u))
        haskey(M, nm) || error("domain $(d.name): no material $(nm) (entry $(d.equation))")
        val = M[nm]; push!(out, val isa AbstractArray ? collect(val) : fill(val, n))
    end
    return out
end

function _extension1D(x, own, a; q = 4, m = q + 3)
    n = length(x); idx = findall(own); rank = zeros(Int, n); rank[idx] .= 1:length(idx)
    Ii, Jj, Vv = Int[], Int[], Float64[]
    for (k, i) in enumerate(idx); push!(Ii, i); push!(Jj, k); push!(Vv, 1.0); end
    for i in 1:n
        own[i] && continue; abs(x[i] - a) <= 4 || continue
        near = sort(idx; by = j -> abs(x[j] - a))[1:m]
        V = [(x[j] - a)^e for j in near, e in 0:q]; r = [(x[i] - a)^e for e in 0:q]' * pinv(V)
        for (jj, j) in enumerate(near); push!(Ii, i); push!(Jj, rank[j]); push!(Vv, r[jj]); end
    end
    return sparse(Ii, Jj, Vv, n, length(idx)), idx
end

"""
    assembleProblem(P::FamousProblem; ω, n, a, scheme = P.defaults.scheme, q = 4) -> NamedTuple

1-D problems with two domains and one :nitsche interface (e.g. "1DelasticBarTwoLayers"). Returns the operator `A` on
the unknowns (owned nodes of domain 1, then of domain 2: indices `iA`, `iB`), the grid `x` and the blocks.
"""
function assembleProblem(P::FamousProblem; ω, n::Integer, a::Real, scheme::Symbol = P.defaults.scheme, q::Integer = 4)
    length(P.domains) == 2 && length(P.interfaces) == 1 && P.interfaces[1].method === :nitsche ||
        error("assembleProblem: only the 1-D two-domain Nitsche problems for now")
    dA, dB = P.domains; I1 = P.interfaces[1]; γp = something(I1.penalty, 10.0)
    x = collect(0.0:n-1); CI = [CartesianIndex(i) for i in 1:n]
    c0 = searchsortedlast(x, a); sa = 2 * (a - x[c0]) - 1
    function layer(d, φ, stiff)
        p = problemRecipeParameters(d.equation, scheme); rec = makeOPTsemiSymbolic(p); sch = CutCellScheme(p)
        bF = nitscheBoundaryScheme(p, :flux); bV = nitscheBoundaryScheme(p, :value); bT = nitscheBoundaryScheme(p, :testgrad)
        pd = max(bF.maxDegree, bV.maxDegree, bT.maxDegree, sch.maxDegree)
        bmom = nitschePointMoments1D(c0, sa, pd)
        models = problemModels(d, ω, n)
        fam = (models = models, modelPoints = size(models[1]), Δ = (1.0,), modelName = "problem1D")
        prep = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => rec, "modelFam" => fam,
            "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "representation" => "matrixfree"))["numOperators"])
        geom = CutCellGeometry(levelSetFromFunction(φ, (x,)); maxDegree = sch.maxDegree)
        K = nitscheRowsToSparse(cutCellRows(sch, geom, CI, models, prep; side = :minus).A, n)
        mask = vec([any(φ(SVector(xi + dd)) <= 0 for dd in (-1.0, 0.0, 1.0)) for xi in x])
        unitM = [fill(stiff, n) for _ in models]; oneM = [fill(1.0, n) for _ in models]
        Fm = nitscheRowsToSparse(nitscheBoundaryRows(bF, bmom, CI, models, prep), n)
        S = nitscheRowsToSparse(nitscheBoundaryRows(bT, bmom, CI, unitM, prep), n)
        V = nitscheRowsToSparse(nitscheBoundaryRows(bV, bmom, CI, oneM, prep), n)
        return (; K, F = Fm, S, V, mask, prep, models)
    end
    stiffness(d) = maximum(abs, last(problemModels(d, ω, n)))     # the flux coefficient (last var: μ, b, …)
    bA, bB = stiffness(dA), stiffness(dB)
    LA = layer(dA, p -> p[1] - a, bA); LB = layer(dB, p -> a - p[1], bB)
    EA, iA = _extension1D(x, x .<= a, a; q = q); EB, iB = _extension1D(x, x .> a, a; q = q)
    AA, AB, BA, BB = nitscheWeldedBlocks(LA, LB, γp, max(bA, bB); symmetric = true)
    DA = Diagonal(Float64.(LA.mask)); DB = Diagonal(Float64.(LB.mask))
    Afull = [DA * AA * EA  DA * AB * EB; DB * BA * EA  DB * BB * EB]
    return (; A = blockdiag(EA, EB)' * Afull, iA, iB, x, LA, LB)
end

# ---------------------------------------------------------------------------------------------------------------
# assembleProblem, 2-D / 3-D fluid–solid u + p (28 Dec 2026): problems with one acoustic and one elastic domain and
# the interface condition fluidSolidUPFreq{2D,3D}_m (2DfluidSolidUPFreq, 2DoceanColumnUP, 2DfluteUP, 3DjapanTrenchUP).
# The operator is the one of src/fluidSolid/fluidSolidCut.jl (cut cells, σ·n = 0 and ∂p/∂n = 0 ghosts, the Γ integrals
# carrying σ·n = −p n and ∂ₙp = ρf ω² u·n), built with the recipe of the problem's ELASTIC entry (weak OPT3 by
# default). Caller's part, as before: the level set, the material arrays, the outer boundary rows, the source.
# ---------------------------------------------------------------------------------------------------------------
"weak frequency recipe of a 2-D/3-D entry (OPT3 as the src fluid–solid runs) and its CutCellScheme"
function problemCutRecipe(eq::AbstractString, D::Integer; scheme::Symbol = :OPT3)
    scheme === :OPT3 || error("problemCutRecipe: OPT3 only for now (the u + p ghost path is OPT3)")
    itp = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1)
    p = Dict{String,Any}("famousEquationType" => eq, "Δ" => ntuple(_ -> 1.0, D), "orderBtime" => 1,
        "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => itp, "materItpl" => itp, "recipe_backend" => :cpu)
    return makeOPTsemiSymbolic(p), CutCellScheme(p)
end

"""
    assembleProblem(P, ls, dx; λ, μ, ρ, γ = nothing, γf = nothing, recipe = nothing, kw...) -> (parts, operator)

u + p problems: `ls` the CutLevelSet (φ ≤ 0 solid), λ, μ, ρ, γ solid arrays extended over the grid, ρf and cf of the
fluid domain from its materials (or keywords). `operator(ω)` = cutUPOperator(parts, ω). `recipe` = (recipe, scheme)
to reuse one already built.
"""
function assembleProblem(P::FamousProblem, ls, dx; λ, μ, ρ, γ = nothing, γf = nothing, recipe = nothing, kw...)
    any(i -> startswith(i.condition, "fluidSolidUPFreq"), P.interfaces) ||
        error("assembleProblem(P, ls, dx): u + p problems only")
    solid = only(filter(d -> occursin("elastic", d.equation), P.domains))
    fluidD = filter(d -> occursin("acoustic", d.equation), P.domains)
    D = length(size(ls.φ))
    rs = recipe === nothing ? problemCutRecipe(solid.equation, D) : recipe
    mf = isempty(fluidD) ? Dict{Symbol,Any}() : only(fluidD).materials
    ρf = get(kw, :ρf, get(mf, :ρ, 1000.0)); cf = get(kw, :cf, get(mf, :c, 1500.0))
    rest = Dict(k => v for (k, v) in kw if !(k in (:ρf, :cf)))
    parts = FluidSolidCut.cutUPParts(rs..., ls, dx; λ = λ, μ = μ, ρ = ρ, γ = γ, γf = γf, ρf = ρf, cf = cf,
        fluid = !isempty(fluidD), rest...)
    return parts, ω -> FluidSolidCut.cutUPOperator(parts, ω)
end
