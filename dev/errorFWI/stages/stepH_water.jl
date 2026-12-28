# Step H2 -- why CONV and OPT5 diverge when the water is one more material (μ = 0) of a single operator: symmetry and spectrum on a small box.
include(joinpath(EF_DIR, "lib", "cutSH.jl"))
"Classical conservative finite differences: -∇·(μ∇u) with μ at the half cells (mean = :arith or :harm); time levels as the recipes (collocated)."
function consFD(D::Disc, μ, ρ; mean=:arith)
    n1, n2 = D.g.nx, D.g.nz; L(i, j) = i + (j - 1) * n1; I, J, V = Int[], Int[], Float64[]; hm(a, b) = mean === :arith ? (a + b) / 2 : a + b == 0 ? 0.0 : 2a * b / (a + b)
    for j in 2:n2-1, i in 2:n1-1, (a, b) in ((1, 0), (-1, 0), (0, 1), (0, -1)); m = hm(μ[i, j], μ[i+a, j+b]) / D.h^2; append!(I, (L(i, j), L(i, j))); append!(J, (L(i, j), L(i + a, j + b))); append!(V, (m, -m)); end
    K = sparse(I, J, V, D.n, D.n); e = edgeRows(D.g, 1); ed = Set(e); M = spdiagm([k in ed ? 0.0 : ρ[k] / D.dt^2 for k in 1:D.n]); return [M + sparse(e, e, ones(length(e)), D.n, D.n), K - 2M, M]
end
"Matrices of the three levels for a recipe (edge rows: u = 0)."
recipeFD(D, μ, ρ) = (M = lightMatrices(D, scaled(D, μ; ρ)); e = edgeRows(D.g, 1); M[1] += sparse(e, e, ones(length(e)), D.n, D.n); M)
"Asymmetry of the stiffness, extreme eigenvalues of M⁻¹K, largest amplification factor per step."
function spectrum(D, M)
    ed = Set(edgeRows(D.g, 1)); f = [k for k in 1:D.n if !(k in ed)]; A = [Matrix(m[f, f]) for m in M]; K = A[1] + A[2] + A[3]; Ma = (A[1] - A[2] / 2 .+ A[3]) ./ 2; Ma = (A[1] + A[3]) / 2 - K / 2 .* 0
    n = length(f); F = lu(A[1]); C = [-(F \ A[2]) -(F \ A[3]); Matrix(1.0I, n, n) zeros(n, n)]; λ = eigvals(C); k = argmax(abs.(λ)); ev = eigvals(F \ K)
    return (; asym=norm(K - K') / norm(K), growth=abs(λ[k]), λ=λ[k], kmin=minimum(real, ev), kim=maximum(abs ∘ imag, ev), kmax=maximum(real, ev))
end
function waterSpectra()
    S = Setup(24.0, 24.0, 0.1, 15.0, 10.0, [(5.0, 5.0)], [(5.0, 5.0)]); out = NamedTuple[]
    for (nm, μw, ρw) in (("water", 0.0, 1010 / 1960), ("slow solid 291/1000 m/s", 0.291^2 * 1010 / 1960, 1010 / 1960), ("slow solid, rock density", 0.291^2, 1.0), ("jump R = 0.3", 0.29, 1.0)), θ in (0.0, 25.0)
        w(x, z) = sind(θ) * (x - 12) - cosd(θ) * (z - 12.37) > 1e-9
        for s in (:CONVfd, :consArith, :consHarm, :OPT3w, :OPT5w)
            D = lightDisc(efRecipe("lab2D_SH_div", s in (:consArith, :consHarm) ? :CONVfd : s, (1.0, 1.0, 0.5)), S, 1.0; C=0.4); μ = gridOf(D, (x, z) -> w(x, z) ? μw : 1.0); ρ = gridOf(D, (x, z) -> w(x, z) ? ρw : 1.0)
            r = spectrum(D, s === :consArith ? consFD(D, μ, ρ) : s === :consHarm ? consFD(D, μ, ρ; mean=:harm) : recipeFD(D, μ, ρ)); push!(out, (; medium=nm, tilt=θ, scheme=s, r...)); println(@sprintf("%-26s θ %2.0f %-10s asymmetry %.2e  growth/step - 1 = %9.2e  min Re %.2e  max |Im| %.2e  max Re %.2e", nm, θ, s, r.asym, r.growth - 1, r.kmin, r.kim, r.kmax)); flush(stdout)
        end
    end
    o = mkpath(joinpath(EF_OUT, "stepH")); open(io -> (println(io, join(keys(out[1]), ",")); foreach(r -> println(io, join(values(r), ",")), out)), joinpath(o, "water_spectra.csv"), "w")
end
"""
Conservative finite differences with the classical stress image at a FLAT sea floor (depth zs, on a node or half-way between two nodes): σ_yz odd about
the surface. On a node: u(-1) = u(+1); half-way: no flux through the face. A variant of CONV only (N. Fuji to approve), not a flexOPT operator.
"""
function imageFD(D::Disc, μ, ρ, zs; mean=:arith)
    n1, n2 = D.g.nx, D.g.nz; x = zs / D.h + 1; js = ceil(Int, x - 1e-9); onnode = abs(x - js) < 1e-9; onnode || abs(js - x - 0.5) < 1e-9 || error("sea floor neither on a node nor half-way")
    M = consFD(D, μ, ρ; mean); L(i, j) = i + (j - 1) * n1; K = M[2]
    for i in 2:n1-1
        up = -K[L(i, js), L(i, js-1)]; dn = -K[L(i, js), L(i, js+1)]; K[L(i, js), L(i, js-1)] = 0.0; K[L(i, js), L(i, js)] += -up + (onnode ? dn : 0.0); onnode && (K[L(i, js), L(i, js+1)] -= dn)
    end
    w = Float64[j >= js || i in (1, n1) || j in (1, n2) for i in 1:n1, j in 1:n2] |> vec; W = Diagonal(w); return [W * M[1] + Diagonal(1 .- w), W * K, W * M[3]]
end
function imageTest()
    rows = NamedTuple[]
    for (nm, zf) in (("on a node", h -> 24.0), ("half-way", h -> 24.0 + h / 2)), h in (1.0, 0.5, 0.25)
        zs = zf(h); src = (60.0, 46.0); S = Setup(150.0, 100.0, 0.1, 15.0, 62.0, [src], [(x, 26.0) for x in (56.0, 64.0, 72.0, 80.0, 88.0, 96.0)]); D = lightDisc(efRecipe("lab2D_SH_div", :CONVfd, (1.0, 1.0, 0.5)), S, h); one_ = ones(D.g.nx, D.g.nz)
        X = [exact2D(hypot(r[1] - 60, r[2] - 46), (k - 1) * D.dt, 0.1, 15.0) + exact2D(hypot(r[1] - 60, r[2] - 2zs + 46), (k - 1) * D.dt, 0.1, 15.0) for r in S.rec, k in 1:D.nt]
        run(A) = labForward(TimeSim(D.g, Entry[], D.n, A..., lu(A[1]), D.nt, D.dt), gammaSource(D, S, src); rec=[node(D, r) for r in S.rec]).traces
        wet = gridOf(D, (x, z) -> z < zs - 1e-9 ? 0.0 : 1.0); ρ = ifelse.(wet .== 0, 1010 / 1960, 1.0); A = imageFD(D, one_, one_, zs); e = [norm(run(B) - X) / norm(X) for B in (A, consFD(D, wet, ρ), consFD(D, wet, ρ; mean=:harm))]
        # control without any surface
        X0 = [exact2D(hypot(r[1] - 60, r[2] - 46), (k - 1) * D.dt, 0.1, 15.0) for r in S.rec, k in 1:D.nt]; e0 = norm(run(consFD(D, one_, one_)) - X0) / norm(X0); g = NaN
        if h == 1; a, b = zeros(D.n), sin.(1:D.n) .* cos.((1:D.n) .^ 2) .* vec(Float64[j > zs + 1 && 1 < i < D.g.nx && j < D.g.nz for i in 1:D.g.nx, j in 1:D.g.nz]); F = lu(A[1]); q = Float64[]; for _ in 1:6000; u = F \ (-(A[2] * b) - A[3] * a); a, b = b, u; push!(q, norm(b - a)); end; g = q[end] / q[1000]; end
        push!(rows, (; surface=nm, h, image=e[1], water_arith=e[2], water_harm=e[3], no_surface=e0, growth=g)); println(@sprintf("image %-10s h %.2f  stress image %.3e  conservative with μ=0 water: arithmetic %.3e harmonic %.3e  no surface %.3e  growth %.3g", nm, h, e..., e0, g)); flush(stdout)
    end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(mkpath(joinpath(EF_OUT, "stepH")), "image.csv"), "w")
end
"Exploration practice, Vs = 0 in the water: conservative differences (μ at the half cells) at the sea floor of step G (24.37 cells deep at x = 75), 0, 10, 25 degrees."
function vsZeroTest()
    rows = NamedTuple[]; for θ in (0.0, 10.0, 25.0), h in (1.0, 0.5); S, φ, img = seafloorCase(θ); D = lightDisc(conservativeRecipe(), S, h; C=0.4); X = exactSea(S, img, D); wet = gridOf(D, (x, z) -> φ(x, z) > 1e-9); μ = 1.0 .- wet; ρ = ifelse.(wet, 1010 / 1960, 1.0)
        for mean in (:arith, :harm); A = consFD(D, μ, ρ; mean); u = labForward(TimeSim(D.g, Entry[], D.n, A..., lu(A[1]), D.nt, D.dt), gammaSource(D, S, S.src[1]); rec=[node(D, r) for r in S.rec]).traces
            push!(rows, (; tilt=θ, h, mean, error=norm(u - X) / norm(X), floor_in_cells=mod(24.37 / h, 1))); println(@sprintf("vs0 θ %2.0f h %.2f %s error %.3e", θ, h, mean, rows[end].error)); flush(stdout); end; end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(mkpath(joinpath(EF_OUT, "stepH")), "vs0.csv"), "w")
end
"Conservative CONV on the single sharp interface of stepH_interface.jl (sampled μ, no treatment), against the exact solution."
function consInterface()
    rows = NamedTuple[]; for θ in (0.0, 10.0, 25.0), h in (1.0, 0.5, 0.25); S, φ, pts, ns = interfaceCase(θ); D = lightDisc(conservativeRecipe(), S, h; C=H_C); m = twoMedia(D, φ, H_A, H_B); x = layeredSH([H_A, H_B], [0.0], ns, pts, hTimes(D), 0.1, 15.0)
        for mean in (:arith, :harm); A = consFD(D, m[1], m[2]; mean); u = labForward(TimeSim(D.g, Entry[], D.n, A..., lu(A[1]), D.nt, D.dt), gammaSource(D, S, S.src[1]); rec=[node(D, r) for r in S.rec]).traces
            push!(rows, (; tilt=θ, h, mean, error=norm(u - x) / norm(x))); println(@sprintf("consint θ %2.0f h %.2f %s error %.3e", θ, h, mean, rows[end].error)); flush(stdout); end; end
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(H_OUT, "interface_conservative.csv"), "w")
end
