# test/lib/manufactured.jl -- periodic manufactured solutions on [0, 2π]^d
#
# Same media, fields, schemes and error measure as the benchmarks of the paper (helpers/cmame/bench1D.jl and
# bench2D.jl, scripts/runWavePeriodicFDvsOPT.jl), written here without their plotting and file dependencies, so
# that the numbers can be compared directly with helpers/cmame/outputs/bench*_quick.csv.
#
#   field    u = p cos(θ),  θ = k·x - ωt,  k = (2, 1)
#   medium   m(x) = m0 (1 + a cos(q·x)),  a = 0.15:  homogeneous (a = 0), same wavelength as the field (q = k),
#            three times shorter (q = 3k)
#   force    f = L u, computed by hand from the equation
#   residual RMS[(A u - Γ f) / Σ|Γ|]

using LinearAlgebra, SparseArrays, Statistics, KernelAbstractions

const BASE = (ρ=2.0, μ=3.0, λ=4.0, v=2.0, κ=2.5)
const WAVE = (2.0, 1.0)
const MEDIA = Dict("homogeneous" => (0.0, (0.0, 0.0)), "sameWave" => (0.15, (2.0, 1.0)), "shortWave" => (0.15, (6.0, 3.0)))
const PROBLEMS = Dict(
    "1DpoissonHetero" => (; physics=:poisson, d=1, time=false),
    "1DsismoFreqHetero" => (; physics=:shFrequency, d=1, time=false),
    "2DpoissonHetero" => (; physics=:poisson, d=2, time=false),
    "2DacousticTime" => (; physics=:acoustic, d=2, time=true),
    "2DsismoTimeIsoHeteroForce" => (; physics=:elastic, d=2, time=true))

"Value and gradient of the material `key` at x."
function material(medium, key, x)
    a, q = MEDIA[medium]; m0 = getproperty(BASE, key); q = collect(q[1:length(x)])
    return m0 * (1 + a * cos(dot(q, x))), -m0 * a * sin(dot(q, x)) .* q
end

"Fastest wave velocity of the reference medium."
speed(physics) = physics === :elastic ? sqrt((BASE.λ + 2BASE.μ) / BASE.ρ) : physics === :acoustic ? BASE.v : sqrt(BASE.μ / BASE.ρ)
frequencySH(d) = 0.8 * sqrt(BASE.μ / BASE.ρ) * norm(WAVE[1:d])

"Exact field and force at x (and time t); `branch` = :P or :S for the elastic case."
function exact(problem, medium, x, t; branch=:P)
    k = collect(WAVE[1:length(x)]); k2 = dot(k, k); m(key) = material(medium, key, x)
    if problem.physics === :poisson                      # ∇·(κ∇u) = f
        κ, dκ = m(:κ); θ = dot(k, x)
        return [cos(θ)], [-dot(dκ, k) * sin(θ) - κ * k2 * cos(θ)]
    elseif problem.physics === :shFrequency              # ρω²u + ∇·(μ∇u) = f
        ρ, _ = m(:ρ); μ, dμ = m(:μ); θ = dot(k, x)
        return [cos(θ)], [(ρ * frequencySH(length(x))^2 - μ * k2) * cos(θ) - dot(dμ, k) * sin(θ)]
    elseif problem.physics === :acoustic                 # ∂²u/∂t² - v²∇²u = f
        v, _ = m(:v); ω = 0.8 * BASE.v * sqrt(k2); θ = dot(k, x) - ω * t
        return [cos(θ)], [(v^2 * k2 - ω^2) * cos(θ)]
    end                                                  # ρ ∂²u/∂t² - ∇·σ = f
    ρ, _ = m(:ρ); μ, dμ = m(:μ); λ, dλ = m(:λ)
    kh = k / sqrt(k2); p = branch === :P ? kh : [-kh[2], kh[1]]
    c = branch === :P ? speed(:elastic) : sqrt(BASE.μ / BASE.ρ)
    ω = 0.8 * c * sqrt(k2); θ = dot(k, x) - ω * t
    stiffness = μ * k2 .* p .+ (λ + μ) * dot(k, p) .* k
    gradients = dλ .* dot(k, p) .+ dot(dμ, k) .* p .+ k .* dot(dμ, p)
    return p .* cos(θ), (stiffness .- ρ * ω^2 .* p) .* cos(θ) .+ gradients .* sin(θ)
end

# ---------------------------------------------------------------- operators

"""
    operator(equation, scheme, h; dt) -> numerical recipe

`scheme`: "FD3" (conventional finite differences), "OPT3", "OPT5", or "OPT5mix", whose test function is
4/15 hat(h) + 11/15 hat(2h) (order 6 instead of 4 in a heterogeneous medium).
"""
function operator(equation, scheme, h; dt=nothing)
    scheme == "OPT5mix" || return compiled(recipe(equation, scheme, h; dt))
    w = (4 / 15, 11 / 15); combinations = vec(collect(Iterators.product(ntuple(_ -> 1:2, PROBLEMS[equation].d)...)))
    ops = [compiled(recipe(equation, "OPT5", h; dt, hats=c)) for c in combinations]
    weights = [prod(w[a] for a in c) / sum(real(evaluate(g, Dict())) for g in op.Γ[:, 1, 1, 1]) for (c, op) in zip(combinations, ops)]
    mix(field) = [Mixture(weights, [getproperty(op, field)[i] for op in ops]) for i in CartesianIndices(getproperty(ops[1], field))]
    return merge(ops[1], (A=mix(:A), Γ=mix(:Γ)))
end

"Weighted sum of the same coefficient in several recipes."
struct Mixture
    weights::Vector{Float64}
    coefficients::Vector{Any}
end
evaluate(c::Mixture, values) = sum(w * evaluate(r, values) for (w, r) in zip(c.weights, c.coefficients))

function recipe(equation, scheme, h; dt=nothing, hats=nothing)
    (; d, time) = PROBLEMS[equation]
    fd = scheme == "FD3"; P = parse(Int, scheme[end:end])
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=(P - 1) / 2, offsetTime=time ? 1.0 : 0.0, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}("famousEquationType" => equation, "Δ" => (ntuple(_ -> Float64(h), d)..., (time ? (Float64(dt),) : ())...),
        "orderBtime" => time ? (fd ? -1 : 1) : 0, "orderBspace" => fd ? -1 : 1,
        "pointsInSpace" => P, "pointsInTime" => time ? 3 : 1, "supplementaryOrder" => fd ? 0 : 2,
        "fieldItpl" => itpl, "materItpl" => itpl, "nuGeometryMode" => :middle,
        "taylorInverseMode" => :hierarchical_constrained, "recipe_backend" => KernelAbstractions.CPU(),
        "variationalForm" => fd ? :strong : :weak)
    if hats !== nothing && any(!=(1), hats)
        knots = Any[a == 1 ? collect(1:P) : flexOPTRefPoints([-a, 0, a], P) for a in hats]
        time && push!(knots, [1, 2, 3])
        p["trialFunctionRefPoints"] = length(knots) == 1 ? knots[1] : Tuple(knots)
    end
    return redirect_stdout(() -> makeOPTsemiSymbolic(p)["recette"], devnull)
end

function compiled(r)
    nodes = vec(r.nodes[1]); centre = nodes[r.centresIndices[1]]
    return (A=flexOPT._compile_coefficient_recipes(r.lhs.Ajiννᶜ), Γ=flexOPT._compile_coefficient_recipes(r.rhs.Γjiννᶜ),
        variables=r.lhs.varM, offsets=[Tuple(Int.(n - centre)) for n in nodes],
        nfields=r.numbersOfTheSystem.numbersOfTheSystemL.NtypeofFields)
end

"Value of one coefficient; `values` gives the materials at the nodes (1 for the placeholders of the force)."
function evaluate(c, values)
    c isa flexOPT.AffineCoefficientRecipe && return c.constant + sum((w * get(values, v, 1.0) for (w, v) in zip(c.weights, c.vars)); init=0.0)
    hasproperty(c, :vars) && return isempty(c.vars) ? c.constant : c.f([get(values, v, 1.0) for v in c.vars])
    return complex(evaluate(c.real_recipe, values), evaluate(c.imag_recipe, values))
end

"Materials at the nodes of the stencil centred on x; ω is a material of the frequency-domain entry."
function materialsAt(op, d, medium, x, h; ω=frequencySH(d))
    values = Dict{Any,Any}()
    for (j, o) in pairs(op.offsets), i in axes(op.variables, 1)
        symbol = op.variables[i, j]; text = string(symbol)
        key = occursin("ρ", text) ? :ρ : occursin("μ", text) ? :μ : occursin("λ", text) ? :λ : occursin("κ", text) ? :κ :
            startswith(lowercase(text), "v") ? :v : nothing
        values[symbol] = key !== nothing ? material(medium, key, x .+ h .* o[1:d])[1] : occursin("ω", text) ? ω :
            startswith(text, "c") ? 1.0 :        # constant factor of "2DpoissonHetero"
            error("unknown material \"$text\" in this entry of famousEquations")   # never a silent default value
    end
    return values
end

# ---------------------------------------------------------------- measures

const CFL = 0.18                            # time step of the 2-D time-domain benchmarks

"RMS residual of the discrete equation on the exact solution, n points per axis (at most ~768 stencils sampled)."
function residual(equation, op, medium, n)
    problem = PROBLEMS[equation]; (; d, time, physics) = problem
    h = 2π / n; dt = time ? CFL * h / speed(physics) : 0.0
    lengths = (ntuple(_ -> n, d)..., (time ? (max(8, n),) : ())...)
    stride = max(1, ceil(Int, (prod(lengths) / 768)^(1 / length(lengths))))
    centres = Iterators.product((0:stride:L-1 for L in lengths)...)
    branches = physics === :elastic ? (:P, :S) : (:P,)
    Γ = [real(evaluate(op.Γ[j, k, i, 1], Dict())) for j in eachindex(op.offsets), k in 1:op.nfields, i in 1:op.nfields]
    volume = [sum(abs, Γ[:, :, i]) for i in 1:op.nfields]
    total = 0.0; count = 0
    for I in centres
        x = h .* collect(Float64, I[1:d]); t = time ? dt * I[end] : 0.0
        values = materialsAt(op, d, medium, x, h)
        A = [evaluate(op.A[j, k, i, 1], values) for j in eachindex(op.offsets), k in 1:op.nfields, i in 1:op.nfields]
        for branch in branches
            r = zeros(ComplexF64, op.nfields)
            for (j, o) in pairs(op.offsets)
                u, f = exact(problem, medium, x .+ h .* o[1:d], time ? t + dt * o[end] : 0.0; branch)
                for i in 1:op.nfields, k in 1:op.nfields
                    r[i] += A[j, k, i] * u[k] - Γ[j, k, i] * f[k]
                end
            end
            total += sum(abs2, r ./ volume); count += op.nfields
        end
    end
    return sqrt(total / count)
end

"Relative L2 error of the solution of A u = Γ f on the periodic 1-D grid (Poisson: up to a constant)."
function solutionError1D(equation, op, medium, n)
    problem = PROBLEMS[equation]; h = 2π / n
    A = zeros(n, n); b = zeros(n); u = zeros(n)
    for i in 1:n
        x = [(i - 1) * h]; values = materialsAt(op, 1, medium, x, h)
        u[i] = exact(problem, medium, x, 0.0)[1][1]
        for (j, o) in pairs(op.offsets)
            column = mod1(i + o[1], n)
            A[i, column] += real(evaluate(op.A[j, 1, 1, 1], values))
            b[i] += real(evaluate(op.Γ[j, 1, 1, 1], Dict())) * exact(problem, medium, [(column - 1) * h], 0.0)[2][1]
        end
    end
    problem.physics === :poisson || return norm(A \ b - u) / norm(u)
    w = ([A ones(n); ones(1, n) 0.0]\[b; 0.0])[1:n]
    w .-= mean(w); u .-= mean(u)
    return norm(w - u) / norm(u)
end

order(coarse, fine) = log2(coarse / fine)   # for grids n and 2n
