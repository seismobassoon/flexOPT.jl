# dev/spherical25D_dec2026/axis_rows_check.jl -- first test of lib/axisRows.jl (NOT RUN YET, 21 Dec 2026); no solve, no PREM.
# Uniform isotropic block, no cut. SPH25_M = 0,1,2
#  1. same row as the recipe on an interior column (s = 8.5), applied to a smooth field (mass, stiffness): sign and scale;
#  2. rigid motion (m = 0: U_z = 1; m = 1: U_s = 1, U_φ = −1): K u = 0 (rows) and wᵀK = 0 (columns: the adjoint, which is
#     what a source on the axis sees), old signed rows against fold :row and :cell and mirror;
#  3. exact weak residual on a regular quadratic field, columns ½, 3/2, 5/2: (K u)_i against ∫ s W f + edges → compared with
#     the same field on a grid twice finer is left to source_freq.jl.
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl")); include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using LinearAlgebra, SparseArrays, Printf
ng = 4; sC = collect((1:18) .- ng .- 0.5); zC = collect(-11.0:11.0); sh = (length(sC), length(zC)); Np = prod(sh); LI = LinearIndices(sh); CI = CartesianIndices(sh)
S = [sC[I[1]] for I in CI]; one_ = ones(sh); zer = zeros(sh); λ, μ, ρ = 1.0, 1.0, 1.0
C = Dict(k => v .* one_ for (k, v) in (:C11 => λ+2μ, :C22 => λ+2μ, :C33 => λ+2μ, :C12 => λ, :C13 => λ, :C23 => λ, :C44 => μ, :C55 => μ, :C66 => μ,
                                       :C14 => 0.0, :C24 => 0.0, :C43 => 0.0, :C56 => 0.0))
stiff = Any[S .* C[:C11], S .* C[:C12], S .* C[:C14], S .* C[:C22], S .* C[:C24], S .* C[:C44], C[:C13], C[:C23], C[:C43], C[:C33] ./ S,
            S .* C[:C55], S .* C[:C56], S .* C[:C66], C[:C55], C[:C56], C[:C66], C[:C55] ./ S, C[:C56] ./ S, C[:C66] ./ S]
φ = -one_; allOwn = collect(1:Np); right = vec(Float64.(S .> 0)); far = vec(Float64.(S .> 2))
for m in parse.(Int, split(get(ENV, "SPH25_M", "0,1,2"), ","))
    rec, _ = freqRecipe25D("2p5DsphericalAnisoElasticFreqSingleForce_m$(m)"; pts = 5)
    AK = weakVolume25D(rec, Any[zer, stiff...], "axchkK").A_unknown; AM = weakVolume25D(rec, Any[S .* ρ, (zer for _ in 1:19)...], "axchkM").A_unknown
    P2, unk = parityMap25D(sh, allOwn, sC, ((-1.0)^(m + 1), (-1.0)^(m + 1), (-1.0)^m))
    # 1. interior column: axisRows with the plain expansion against the recipe
    i0 = findfirst(==(8.5), sC); RK, RM = axisSolidRows(m, φ, sC, zC, C, ρ .* one_; cols = [i0])
    u = vcat([vec([sin(0.21sC[I[1]] + a) * cos(0.17zC[I[2]] + b) for I in CI]) for (a, b) in ((0.3, 0.1), (1.1, 0.7), (2.0, 0.4))]...)
    rows = [LI[i0, 12] + (f - 1) * Np for f in 1:3]
    for (nm, A, R) in (("stiffness", AK, RK), ("mass", AM, RM))
        x, y = (_blocked(A, Np, 3) * u)[rows], (R * u)[rows]
        @printf("ROWS m %d %-9s recipe %s  axisRows %s\n", m, nm, join([@sprintf("%+.5e", v) for v in x], " "), join([@sprintf("%+.5e", v) for v in y], " "))
    end
    # 2. rigid motions, rows and columns
    m == 2 && continue
    U = m == 0 ? vcat(zer[:], zer[:], one_[:]) : vcat(one_[:], -one_[:], zer[:]); n = length(unk)
    w = vcat([U[unk .+ (f - 1) * Np] for f in 1:3]...); rk = invperm(sortperm(unk)); pos(i, k, f) = findfirst(==(LI[i, k]), unk) + (f - 1) * n
    Kold = P2' * (Diagonal(repeat(right, 3)) * _blocked(AK, Np, 3)) * P2
    for (nm, K) in (("signed", Kold), ("fold row", foldReduce(AK, axisSolidRows(m, φ, sC, zC, C, ρ .* one_)[1], P2, far, 3)),
                    ("fold cell", foldReduce(AK, axisSolidRows(m, φ, sC, zC, C, ρ .* one_; trial = :cell)[1], P2, far, 3)),
                    ("mirror", foldReduce(AK, mirrorSolidRows(m, φ, sC, zC, C, ρ .* one_; mass = false)[1], P2, far, 3)))
        Ku, wK = K * w, K' * w; d = maximum(abs, diag(K))
        for f in 1:3
            f == 2 && m == 0 && continue
            @printf("RIGID m %d %-9s field %d  K u: %s | wᵀK: %s\n", m, nm, f, join([@sprintf("%+.1e", Ku[pos(ng+j, 12, f)] / d) for j in 1:5], " "),
                    join([@sprintf("%+.1e", wK[pos(ng+j, 12, f)] / d) for j in 1:5], " "))
        end
    end
end
