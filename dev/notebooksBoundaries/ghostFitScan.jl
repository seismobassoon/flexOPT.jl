# dev/notebooksBoundaries/ghostFitScan.jl -- which fit of the ghost nodes is best for OPT3, OPT5, OPT7? (Rayleigh packet of rayleigh2D.jl)
#   SCHEME=OPT7 CASES="0:0.3,20:0" FITS="2:3.5:2,3:4.5:1.5" julia -t2 --project=. dev/notebooksBoundaries/ghostFitScan.jl
# GROWTH=1: instead, growth of the free modes of a disk of 7.3 cells off-centre (all angles of cut), in vs/h; eigenvalues of one time step
# FITS: degree:radius:sigma, in cells
cases = get(ENV, "CASES", "0:0.3"); ENV["CASES"] = ""
source = replace(read(joinpath(@__DIR__, "rayleigh2D.jl"), String), r"\nscheme == \"FD3\" \? runFD3.*" => "\n")
include_string(Main, source, joinpath(@__DIR__, "rayleigh2D.jl"))
function growth(_)
    x = collect(-12:12) .* h; o = ones(25, 25); radius = parse(Float64, get(ENV, "DISK", "7.3"))
    s = ghostFreeSurface(recipe, parameters, [o, (vp^2 - 2vs^2) * (dt / h)^2 .* o, vs^2 * (dt / h)^2 .* o],
        (p, q) -> hypot(p - 0.21h, q + 0.13h) - radius * h, (x, x); fit=ghostFit)
    NP = s.NpointsSpace; solid = findall(vec(s.solid)); columns = [p + f * NP for f in 0:1 for p in solid]; rows = [(p - 1) * 2 + f for f in 1:2 for p in solid]
    n = length(rows); A = lu(Matrix(s.A_unknown[rows, columns])); step = -(A \ Matrix(s.L_known[rows, vcat(columns, columns .+ 2NP)]))
    λ = eigvals([zeros(n, n) I(n); step]); rate = log.(abs.(λ)) .* h / (dt * vs); k = argmax(rate)
    @printf("GROWTH %s: %.2e vs/h at angular frequency %.2f vs/h (%d unknowns, %d modes above 1e-4)\n", scheme, rate[k], abs(angle(λ[k])) * h / (dt * vs), n, count(>(1e-4), rate) ÷ 2)
end
for f in split(get(ENV, "FITS", "2:3.5:2,2:3.5:1,2:2.5:1,3:4.5:2,3:4.5:1.5,3:3.5:1"), ","), q in split(cases, ",")
    degree, radius, sigma = split(f, ":")
    global ghostFit = flexOPT.GhostFit(q=parse(Int, degree), radius=parse(Float64, radius), sigma=parse(Float64, sigma))
    print("FIT degree $degree radius $radius sigma $sigma: ")
    try; (get(ENV, "GROWTH", "0") == "1" ? growth : run)(Tuple(parse.(Float64, split(q, ":")))); catch problem; println("failed, ", first(sprint(showerror, problem), 150)); end
    flush(stdout)
end
