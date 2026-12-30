# dev/cmbSGT/checkCompact.jl -- can the stored SGTs be compact?  (question of N. Fuji, 31 Dec 2026)
#   julia --project=. dev/cmbSGT/checkCompact.jl TSGT_DIR RSGT_DIR
# (a) rank: sources and receivers lie above the stored radii, so at every (ω, l) all columns (4 loads of the TSGT at one depth and
#     4 loads of the RSGT at the surface) should be combinations of 2 P-SV solutions (SH: 1).
# (b) interpolation in r from every 2nd radius, tested on the radii left out: values and derivatives of the 2q nearest radii.
using JLD2, LinearAlgebra, Printf
dT, dR = ARGS[1:2]; rel(x) = @sprintf("%.1e", x)
"Weights (values, derivatives) at x of the polynomial matching f and f' at the nodes."
function hermiteWeights(xs, x)
    c = sum(xs) / length(xs); s = maximum(abs, xs .- c); n = 2length(xs)
    V = vcat([((a - c) / s)^j for a in xs, j in 0:n-1], [j == 0 ? 0.0 : j * ((a - c) / s)^(j - 1) / s for a in xs, j in 0:n-1])
    w = V' \ [((x - c) / s)^j for j in 0:n-1]
    return w[1:end÷2], w[end÷2+1:end]
end
for k in (102, 205, 307, 409)
    A = load(joinpath(dT, @sprintf("w%05d.jld2", k))); B = load(joinpath(dR, @sprintf("w%05d.jld2", k)))
    r = A["r_km"]; a = ComplexF64.(A["rad"]); b = ComplexF64.(B["rad"]); f = A["ω"] / 2π; nr = length(r); lm = min(size(a, 3), size(b, 3)) - 1
    ls = unique(round.(Int, range(2, 0.97lm; length=25))); s3 = 0.0; s2 = Inf; sT = 0.0; h2 = 0.0; eH = Dict(q => 0.0 for q in (1, 2, 3))
    for l in ls
        kr = max(l, 10) / 3700
        P(x) = vcat(x[:, 1:4, l+1], x[:, 5:8, l+1] ./ kr, x[:, 9:12, l+1], x[:, 13:16, l+1] ./ kr)
        H(x) = vcat(x[:, 17:18, l+1], x[:, 19:20, l+1] ./ kr)
        nrm(M) = M ./ [max(norm(c), 1e-300) for c in eachcol(M)]'
        σ = svdvals(nrm(hcat(P(a), P(b)))); s3 = max(s3, σ[3] / σ[1]); s2 = min(s2, σ[2] / σ[1])
        σt = svdvals(nrm(P(a))); sT = max(sT, σt[3] / σt[1])
        σh = svdvals(nrm(hcat(H(a), H(b)))); h2 = max(h2, σh[2] / σh[1])
        keep = findall(i -> r[i] > 3630 && isodd(i), 1:nr)              # one PREM layer, every 2nd radius (10 km)
        for q in keys(eH), j in (1:4..., 9:12...)
            u = a[:, j, l+1]; du = a[:, j+4, l+1]; m = maximum(abs, u[keep]); m == 0 && continue
            for i in keep[q]+1:2:keep[end-q+1]-1
                nd = i-2q+1:2:i+2q-1; w0, w1 = hermiteWeights(r[nd], r[i])
                eH[q] = max(eH[q], abs(dot(w0, u[nd]) + dot(w1, du[nd]) - u[i]) / m)
            end
        end
    end
    λ = 7.2 / f
    println("RESULT f=$(round(f; digits=3)) Hz, $(length(ls)) values of l up to $(maximum(ls)): P-SV, TSGT(200 km)+RSGT(0 km): sigma3/sigma1 ≤ $(rel(s3)) (sigma2/sigma1 ≥ $(rel(s2))), TSGT alone $(rel(sT)); SH sigma2/sigma1 ≤ $(rel(h2)); ",
            "interpolation from radii every 10 km (S wavelength $(round(λ; digits=0)) km): 2 radii $(rel(eH[1])), 4 radii $(rel(eH[2])), 6 radii $(rel(eH[3]))")
end
