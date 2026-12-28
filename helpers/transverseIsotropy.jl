# helpers/transverseIsotropy.jl -- Claude-authored, December 2026
#
# Material side of the anisotropic entries of famousEquations: from the five constants
# (A, C, F, L, N) and a symmetry vector to the c_IJ arrays in the order of `vars`,
# and from quality factors to the relaxation constants of the memory variables.
#
#   A = ρ Vph²   C = ρ Vpv²   L = ρ Vsv²   N = ρ Vsh²   F = η (A - 2L)
#
# Axes: 1 = x, 2 = y (the k direction in 2.5-D), 3 = z. VTI is axis = (0, 0, 1).

module TransverseIsotropy

using LinearAlgebra

export tiVoigt, tiModels, anisotropicModels, relaxationRates, relaxationWeights, complexModulus, christoffel

const VOIGT = [1 6 5; 6 2 4; 5 4 3]
const PAIRS = ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2))

"""
    tiVoigt(A, C, F, L, N, axis) -> 6×6 stiffness

C_ijkl = (A-2N) δij δkl + N (δik δjl + δil δjk) + (F-A+2N)(δij nk nl + ni nj δkl)
         + (L-N)(δik nj nl + δil nj nk + δjk ni nl + δjl ni nk) + (A+C-2F-4L) ni nj nk nl
The vector is normalised here; its sign does not matter. The constants may be complex.
"""
function tiVoigt(A, C, F, L, N, axis)
    r = sqrt(sum(abs2, axis))
    r > 0 || throw(ArgumentError("the symmetry vector is zero"))
    n = axis ./ r
    δ(i, j) = i == j
    T = float(promote_type(typeof.((A, C, F, L, N))..., eltype(n)))
    c = Matrix{T}(undef, 6, 6)
    for (I, (i, j)) in enumerate(PAIRS), (J, (k, l)) in enumerate(PAIRS)
        c[I, J] = (A - 2N) * δ(i, j) * δ(k, l) + N * (δ(i, k) * δ(j, l) + δ(i, l) * δ(j, k)) +
            (F - A + 2N) * (δ(i, j) * n[k] * n[l] + n[i] * n[j] * δ(k, l)) +
            (L - N) * (δ(i, k) * n[j] * n[l] + δ(i, l) * n[j] * n[k] +
                       δ(j, k) * n[i] * n[l] + δ(j, l) * n[i] * n[k]) +
            (A + C - 2F - 4L) * n[i] * n[j] * n[k] * n[l]
    end
    return c
end

"Christoffel matrix Γ_ik = C_ijkl p_j p_l of a 6×6 stiffness."
christoffel(c, p) = [sum(c[VOIGT[i, j], VOIGT[k, l]] * p[j] * p[l] for j in 1:3, l in 1:3)
                     for i in 1:3, k in 1:3]

# names of the constants that vanish when y = 0 is a mirror plane
_breaksMirror(I, J) = (I in (4, 6)) != (J in (4, 6))

"""
    anisotropicModels(vars, stiffness, inertia; k=0, relaxation=[], rates=[]) -> Vector of arrays

Arrays in the order of `vars = famousEquations(name)[1].vars`. `stiffness` and each entry of
`relaxation` are arrays of 6×6 matrices (one per node), `inertia` the array of ρ (time) or m
(frequency), `rates` the numbers ω_l. For a "Homo" entry the same arguments give one number per material. On the grid Δ = 1 everything is to be scaled before.
"""
function anisotropicModels(vars, stiffness, inertia; k=0.0, relaxation=[], rates=Float64[])
    names = [_variableName(v) for v in vars]
    length(relaxation) == length(rates) || throw(ArgumentError("one rate per relaxation array"))
    used = Set{Tuple{Int,Int}}()
    # "Homo" entries: the materials do not depend on position, one number each
    constant(name, a) = homogeneous[name] ? only(unique(a)) : a
    homogeneous = Dict(zip(names, .!occursin.('(', string.(vars))))
    if any(values(homogeneous)) && !all(allequal, (stiffness, inertia, relaxation...))
        throw(ArgumentError("this entry is for a homogeneous medium: take the Hetero one"))
    end
    models = map(names) do name
        name in ("ρ", "m") && return constant(name, inertia)
        if (r = match(r"^ω(\d+)$", name)) !== nothing
            return constant(name, fill(rates[parse(Int, r[1])], size(inertia)))
        end
        r = match(r"^([cqs])(\d)(\d)(?:_(\d+))?$", name)
        r === nothing && error("unknown material name $name")
        I, J = parse(Int, r[2]), parse(Int, r[3])
        push!(used, (I, J))
        source = r[4] === nothing ? stiffness : relaxation[parse(Int, r[4])]
        factor = k^(findfirst(==(r[1]), ("c", "q", "s")) - 1)
        return constant(name, [factor * m[I, J] for m in source])
    end
    # refuse a symmetry vector that the chosen equation cannot carry
    general = any(p -> _breaksMirror(p...), used)
    if !general
        scale = maximum(m -> maximum(abs, m), stiffness)
        for source in (stiffness, relaxation...), m in source, I in 1:6, J in I:6
            _breaksMirror(I, J) && abs(m[I, J]) > 1e-10 * scale && throw(ArgumentError(
                "c$I$J ≠ 0: the symmetry vector is neither in the x-z plane nor along y. " *
                "Use the 2.5-D \"General\" entry (k = 0 for a 2-D problem) or the 3-D one."))
        end
    end
    return models
end

_variableName(v) = String(first(split(string(v), '(')))

"""
    tiModels(vars; A, C, F, L, N, axis, inertia, k=0, yields=nothing, rates=[])

Same from the five constants. Each of A, C, F, L, N is an array over the nodes, `axis` one vector
or an array of vectors. Viscoelastic: `yields[l]` is a NamedTuple (A, C, F, L, N) of relaxation
constants, D^l being the same formula applied to them. Every D^l must be positive semi-definite,
otherwise the medium would create energy in some deformation: this is checked.
"""
function tiModels(vars; A, C, F, L, N, axis, inertia, k=0.0, yields=nothing, rates=Float64[])
    axes = eltype(axis) <: Number ? fill(axis, size(A)) : axis
    stiffness = tiVoigt.(A, C, F, L, N, axes)
    relaxation = yields === nothing ? [] :
        [tiVoigt.(d.A, d.C, d.F, d.L, d.N, axes) for d in yields]
    for D in relaxation, (c, d) in zip(stiffness, D)
        minimum(eigvals(Symmetric(d))) >= -1e-10 * maximum(abs, c) || throw(ArgumentError(
            "a relaxation tensor is not positive: these Q values are not compatible (check Q of F)"))
    end
    return anisotropicModels(vars, stiffness, inertia; k, relaxation, rates)
end

# ------------------------------------------------------------------ attenuation

"L relaxation rates (rad/s), logarithmically spaced in the band fmin..fmax (Hz)."
relaxationRates(L, fmin, fmax) = L == 1 ? [2π * sqrt(fmin * fmax)] :
    [2π * fmin * (fmax / fmin)^((l - 1) / (L - 1)) for l in 1:L]

"""
    relaxationWeights(Q, rates, fmin, fmax) -> y

Least-squares weights (Emmerich & Korn 1987) for a constant Q over the band, such that
M(ω) = M_U (1 - Σ y_l ω_l/(iω + ω_l)) has Im M / Re M ≈ 1/Q. Then δM_l = y_l M_U.
"""
function relaxationWeights(Q, rates, fmin, fmax; n=60)
    ω = 2π .* fmin .* (fmax / fmin) .^ range(0, 1; length=n)
    G = [(wl * w + wl^2 / Q) / (w^2 + wl^2) for w in ω, wl in rates]
    y = G \ fill(1 / Q, n)
    all(>=(0), y) || @warn "negative relaxation weight: take fewer mechanisms or another band" y
    return y
end

"Complex modulus at angular frequency ω (convention e^{iωt})."
complexModulus(M, δM, rates, ω) = M - sum(δM[l] * rates[l] / (im * ω + rates[l]) for l in eachindex(rates); init=0.0)

end
