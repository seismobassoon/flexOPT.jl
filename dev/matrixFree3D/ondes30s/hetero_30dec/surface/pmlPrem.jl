# Uniform layer filling PREM (free surface, free CMB, P-SV, no ocean, flattened): largest growth Re p (1/s) over real k, for s_x = 1 + z/(p + al), s_z = 1 + m z/(p + al). Coarse column (dz about 60 km): the waves in question have periods above 80 s.   pmlPrem.jl
include("pmlTheory.jl"); src = read(joinpath(@__DIR__, "box30.jl"), String); using Serialization; ENV["CMB"] = "1"; ref = deserialize(joinpath(@__DIR__, "outputs", "sphereCMB_ext.jls")); const R = ref.R; const prof = ref.prof; r_of(z) = R * exp(z / R)
let a = findfirst("function matAt", src)[1], b = findfirst("zoneOf(z)", src)[1]; include_string(Main, replace(src[a:b-1], "(get(ENV, \"CMB\", \"0\") == \"1\" ? 0.0 : f(:lam))" => "f(:lam)")); end
const zc = -R * log(ref.bottom[1] / R)
function prem(n); h = zc / n; N = 2n + 2; A, B, C, M = (zeros(N, N) for _ in 1:4); S = [1 -1; -1 1] / h; Q = [2 1; 1 2] * h / 6; D = [-1 1; -1 1] / 2
    for i in 1:n; q = [matAt(-zc + (i - 1 + (s - 0.5) / 20) * h) for s in 1:20]; rho = sum(first.(q)) / 20; mu = 20 / sum(1 / x[3] for x in q); Ml = 20 / sum(1 / (x[2] + 2x[3]) for x in q); l = Ml - 2mu; X = [2i - 1, 2i + 1]; Z = [2i, 2i + 2]
        A[X, X] .+= mu * S; A[Z, Z] .+= Ml * S; C[X, X] .+= Ml * Q; C[Z, Z] .+= mu * Q; G = l * D' .- mu * D; B[Z, X] .-= G; B[X, Z] .-= G'; M[X, X] .+= rho * Q; M[Z, Z] .+= rho * Q; end
    L = inv(cholesky(Symmetric(M)).L); (L * A * L', L * B * L', L * C * L'); end
if abspath(PROGRAM_FILE) == @__FILE__
    pl = prem(40); ks = exp.(range(log(2e-5), log(6e-3), 36)); zs = (0.05, 0.4, 0.8, 1.6)
    if get(ENV, "DAMP", "0") == "1"                                    # shift al with a velocity damping d (1/s), times zeta / 1.6
        for al in (0.03, 0.05, 0.08), d in (0.0, 1e-4, 2e-4, 4e-4, 8e-4, 1.6e-3); o = String[]; for z in zs; r = Vector{NTuple{3,Float64}}(undef, length(ks)); Threads.@threads for i in eachindex(ks); g = grow(pl, ks[i], z, al, 0.0, d * z / 1.6); r[i] = (g[1], g[2], ks[i]); end; b = maximum(r); push!(o, @sprintf("%+.1e (T %4.0f s)", b[1] * 0.167, abs(b[1]) < 1e-8 ? 0 : 2pi / max(b[2], 1e-4))); end
            @printf("shift %.2f 1/s, damping %.1e 1/s, growth per step of 0.167 s at zeta %s: %s\n", al, d, string(zs), join(o, "  ")); flush(stdout); end; exit(); end
    for al in (0.0, 0.02, 0.05, 0.1), m in (0.0, 0.01, 0.02, 0.04, 0.07, 0.1); o = String[]; for z in zs; r = Vector{NTuple{3,Float64}}(undef, length(ks)); Threads.@threads for i in eachindex(ks); g = grow(pl, ks[i], z, al, m, 0.0); r[i] = (g[1], g[2], ks[i]); end; b = maximum(r); push!(o, @sprintf("%+.1e (T %4.0f s)", b[1] * 0.167, b[1] < 1e-8 ? 0 : 2pi / max(b[2], 1e-4))); end
        @printf("shift %.2f 1/s, m %.2f, growth per step of 0.167 s at zeta %s: %s\n", al, m, string(zs), join(o, "  ")); flush(stdout); end
end
