# Step G1 -- SH, half space under water: traction-free plane sea floor, flat and tilted, against the exact image solution.
#   run.jl stepG seafloor      h = 1, 1/2, 1/4 (10, 20, 40 points per wavelength at f0)
# with condition: OPT3w, OPT5w (cut cells + ghosts); without: one operator everywhere, μ = 0, ρ = 1010/1960 of the solid in the water.
include(joinpath(EF_DIR, "lib", "cutSH.jl")); using CairoMakie
const G_OUT = mkpath(joinpath(EF_OUT, "stepG")); const G_DEPTH = 24.37
function seafloorCase(θ; T=62.0)
    c0 = (75.0, G_DEPTH); n = (sind(θ), -cosd(θ)); φ(x, z) = n[1] * (x - c0[1]) + n[2] * (z - c0[2])      # solid below
    src = (60.0, 46.0); rec = [(x, Float64(ceil(Int, c0[2] + (x - c0[1]) * tand(θ)) + 1)) for x in (56.0, 64.0, 72.0, 80.0, 88.0, 96.0)]
    S = Setup(150.0, 100.0, 0.1, 15.0, T, [src], rec); q = φ(src...); img = (src[1] - 2q * n[1], src[2] - 2q * n[2]); return S, φ, img
end
exactSea(S, img, D) = [exact2D(hypot(r[1] - S.src[1][1], r[2] - S.src[1][2]), (k - 1) * D.dt, S.f0, S.t0) + exact2D(hypot(r[1] - img[1], r[2] - img[2]), (k - 1) * D.dt, S.f0, S.t0) for r in S.rec, k in 1:D.nt]
function gRun(s, cond, S, φ, h; T=nothing)
    D = lightDisc(efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5)), S, h; C=0.4); src = gammaSource(D, S, S.src[1]); rec = [node(D, r) for r in S.rec]
    cond && return D, (x = freeSim(D, φ, ones(D.g.nx, D.g.nz), 1.0, s); println("   self-check ", x.check, ", cut nodes ", x.ncut); marchCut(x, src, rec)[1])
    wet = gridOf(D, (x, z) -> φ(x, z) > 1e-9); D, labForward(lightSim(D, 1.0 .- wet; ρ=ifelse.(wet, 1010 / 1960, 1.0)), src; rec).traces
end
"One run, kept in the cache; NaN traces if the march blows up."
function gCached(θ, s, c, S, φ, img, h)
    f = joinpath(EF_CACHE, "stepG_run_$(θ)_$(s)_$(c)_$(h).jld2"); D = lightDisc(efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5)), S, h); isfile(f) && return D, JLD2.load(f, "u"), JLD2.load(f, "x")
    u = try; gRun(s, c, S, φ, h)[2]; catch err; err isa ErrorException && occursin("blows up", err.msg) || rethrow(); fill(NaN, length(S.rec), D.nt); end
    x = exactSea(S, img, D); jldsave(f; u, x); return D, u, x
end
gFile(θ) = joinpath(EF_CACHE, "stepG_sea_$(θ).jld2")
"One tilt, saved in the cache (tilts can run in parallel); seafloorPlot gathers them."
function seafloor(θs=(0.0, 10.0, 25.0))
    for θ in θs; rows = NamedTuple[]; keepT = Dict{Any,Any}(); S, φ, img = seafloorCase(θ)
        for (s, c) in ((:OPT5w, true), (:OPT3w, true), (:OPT5w, false), (:OPT3w, false), (:CONVfd, false)); e = Float64[]
            for h in (θ == 0 && c ? (1.0, 0.5, 0.25) : c || s === :OPT3w ? (1.0, 0.5) : (1.0,)); t = @elapsed (D, u, x) = gCached(θ, s, c, S, φ, img, h); push!(e, norm(u - x) / norm(x)); h == 1.0 && (keepT[θ, s, c] = (u, x, D.dt)); println(@sprintf("θ %2.0f %s cond %s h %.2f  error %.3e  (%.0f s)", θ, s, c, h, e[end], t)); flush(stdout); end
            push!(rows, (; tilt=θ, scheme=s, condition=c, e10=e[1], e20=length(e) > 1 ? e[2] : NaN, e40=length(e) > 2 ? e[3] : NaN, order1=length(e) > 1 ? log2(e[1] / e[2]) : NaN, order2=length(e) > 2 ? log2(e[2] / e[3]) : NaN))
        end
        jldsave(gFile(θ); rows, keepT)
    end
end
function seafloorPlot()
    X = [JLD2.load(gFile(θ)) for θ in (0.0, 10.0, 25.0)]; rows = reduce(vcat, [x["rows"] for x in X]); keepT = merge([x["keepT"] for x in X]...)
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(G_OUT, "seafloor.csv"), "w")
    fig = Figure(size=(1500, 900)); for (j, θ) in enumerate((0.0, 25.0)); ax = Axis(fig[1, j], title="sea floor tilted by $(Int(θ))°, h = 1 (10 points per wavelength), raw traces", xlabel="time", ylabel="receiver"); a = 0.45 / maximum(abs, keepT[θ, :OPT5w, true][2])
        for (k, (lab, key, col)) in enumerate((("exact", nothing, :black), ("OPT5, condition", (:OPT5w, true), :blue), ("OPT3, condition", (:OPT3w, true), :green), ("OPT3, no condition", (:OPT3w, false), :red)))
            u, x, dt = keepT[θ, (key === nothing ? (:OPT5w, true) : key)...]; y = key === nothing ? x : u; for r in axes(y, 1); lines!(ax, (0:size(y, 2)-1) .* dt, r .+ a .* y[r, :], color=col, linewidth=k == 1 ? 3 : 1.4, label=r == 1 ? lab : nothing); end; end
        j == 1 && axislegend(ax, position=:lt); end; save(joinpath(G_OUT, "seafloor.png"), fig)
end
"Free march of 6000 steps from a random state: growth of |uⁿ⁺¹ - uⁿ| between steps 1000 and 6000."
function seaStability()
    for θ in (0.0, 10.0, 25.0), s in (:OPT5w, :OPT3w, :CONVfd), c in (true, false); s === :CONVfd && c && continue
        _, φ, _ = seafloorCase(θ); f(x, z) = φ(x + 57, z + 9); S = Setup(36.0, 36.0, 0.1, 15.0, 10.0, [(18.0, 28.0)], [(18.0, 28.0)]); D = lightDisc(efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5)), S, 1.0; C=0.4)
        if c; x = freeSim(D, f, ones(D.g.nx, D.g.nz), 1.0, s); u0 = sin.(1:length(x.free)) .* cos.((1:length(x.free)) .^ 2); g = marchCut(x, [], Int[]; nt=6002, u0)[2]
        else; wet = gridOf(D, (x, z) -> f(x, z) > 1e-9); T = lightSim(D, 1.0 .- wet; ρ=ifelse.(wet, 1010 / 1960, 1.0)); a, b = zeros(D.n), sin.(1:D.n) .* cos.((1:D.n) .^ 2); b[edgeRows(D.g, 1)] .= 0; g = Float64[]
            for _ in 1:6000; u = T.F \ (-(T.A0 * b) - T.Am * a); a, b = b, u; push!(g, norm(b - a)); g[end] < 1e10 || break; end; end
        println(@sprintf("stability θ %2.0f %s cond %s: steps %d, growth 1000->6000: %.3g", θ, s, c, length(g), g[end] / g[min(1000, end)])); flush(stdout)
    end
end
