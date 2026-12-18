# dev/geodynamica_dec2026/stages/radar.jl -- 2-D ground-penetrating radar (TM mode), zero-offset radargram
#
# Equation: famousEquation "2DradarTMFreq" (src/motorsOPT/famousEquations.jl), e^{iωt}:
#     m E − ∂x(ν ∂x E) − ∂z(ν ∂z E) = f,     m = −ω² ε + iω σ,  ν = 1/μ
# scaled by μ0 dx² (grid Δ = 1):  m̂ = dx² (−ω² εr / c² + iω μ0 σ),  ν̂ = 1/μr = 1.
# One sparse LU per frequency, all antenna positions as right-hand sides; Ricker source
# spectrum; time traces by a direct inverse Fourier sum (e^{+iωt}).
# Absorbing frame: mass damping (σ_sponge = ε γ(x), γ quadratic), as dev/japanTrench f_grid.jl.
# Model: air over soil (εr = 6, 1 mS/m), wet layer below 1.4 m (εr = 15, 10 mS/m), a metal pipe
# (σ = 100 S/m) and an air-filled void. Antenna (source = receiver) one cell above the ground.
# Cached: data/dev/geodynamica_dec2026/radar_<hash>.jld2

RADAR = (dx=0.02, xLen=4.0, depth=2.0, air=0.4, sponge=40, spongeR=1e-3,
    soil=(εr=6.0, σ=1e-3), layer=(z=-1.4, εr=15.0, σ=1e-2),
    pipe=(x=1.3, z=-0.5, r=0.06, σ=100.0), void=(x=2.7, z=-0.8, r=0.15),
    f0=0.4e9, t0=4e-9, df=10e6, fmax=1.2e9, xAnt=(0.3, 3.7), dxAnt=0.04, tMax=60e-9, dt=0.1e-9)

radarParams = Dict{String,Any}("stage" => "radar", "codeVersion" => CODE_VERSION["radar"], "radar" => RADAR)
devRedo!("radar", radarParams, GEO_CACHE_DIR, "radar")
radarResult = myProduceOrLoad(radarParams, GEO_CACHE_DIR, "radar") do cfg
    R = RADAR
    c0 = 299_792_458.0; μ0 = 4π * 1e-7
    spg = R.sponge
    xs = collect(range(-spg * R.dx, step=R.dx, length=round(Int, R.xLen / R.dx) + 1 + 2spg))
    zs = collect(range(-R.depth - spg * R.dx, step=R.dx, length=round(Int, (R.depth + R.air) / R.dx) + 1 + 2spg))
    Nx, Nz = length(xs), length(zs); Np = Nx * Nz
    LI = LinearIndices((Nx, Nz))
    εr = fill(1.0, Nx, Nz); σ = zeros(Nx, Nz)
    for j in 1:Nz, i in 1:Nx
        x, z = xs[i], zs[j]
        z > 0 && continue
        εr[i, j], σ[i, j] = z < R.layer.z ? (R.layer.εr, R.layer.σ) : (R.soil.εr, R.soil.σ)
        hypot(x - R.pipe.x, z - R.pipe.z) <= R.pipe.r && (σ[i, j] = R.pipe.σ)
        hypot(x - R.void.x, z - R.void.z) <= R.void.r && (εr[i, j] = 1.0; σ[i, j] = 0.0)
    end
    # sponge: γ(x) quadratic over spg cells on every side, γ0 = 3 v log(1/R) / (2L)
    L = spg * R.dx
    into(i, n) = max(spg + 1 - i, i - (n - spg), 0)
    γ = [3 * (c0 / sqrt(εr[i, j])) * log(1 / R.spongeR) / (2L) * (max(into(i, Nx), into(j, Nz)) * R.dx / L)^2
         for i in 1:Nx, j in 1:Nz]
    recipe = geoRecipe("2DradarTMFreq")
    kAnt = findfirst(z -> z > 0, zs)                     # one cell above the ground
    antX = collect(R.xAnt[1]:R.dxAnt:R.xAnt[2])
    antNode = [LI[argmin(abs.(xs .- x)), kAnt] for x in antX]
    nA = length(antX)
    edge = [LI[i, j] for i in 1:Nx, j in 1:Nz if i == 1 || i == Nx || j == 1 || j == Nz]
    freqs = collect(R.df:R.df:R.fmax)
    ricker(f) = (2 / sqrt(π)) * f^2 / R.f0^3 * exp(-(f / R.f0)^2) * exp(-im * 2π * f * R.t0)   # spectrum (shape only)
    D = zeros(ComplexF64, nA, length(freqs))               # zero-offset data D[antenna, frequency]
    # the operator is linear in (m, ν): assemble three real matrices once (as asama freq.jl)
    zero2 = zeros(Nx, Nz)
    opE = geoAssemble(recipe, [R.dx^2 .* εr ./ c0^2, zero2]; name="radar_Me")           # × (−ω²)
    opS = geoAssemble(recipe, [R.dx^2 * μ0 .* (σ .+ εr .* γ ./ (c0^2 * μ0)), zero2]; name="radar_Ms")   # × iω
    opK = geoAssemble(recipe, [zero2, ones(Nx, Nz)]; name="radar_K")
    Me, Ms, K = opE.A, opS.A, opK.A
    Rf = opK.R
    tLU = 0.0
    for (q, f) in enumerate(freqs)
        ω = 2π * f
        A, _ = geoPin(-(ω^2) .* Me .+ (im * ω) .* Ms .+ K, edge, 1, Np)
        F = zeros(ComplexF64, Np, nA)
        for (s, p) in enumerate(antNode)
            F[p, s] = R.dx^2 * ricker(f)
        end
        B = Rf * F
        B[edge, :] .= 0
        tLU += @elapsed U = lu(A) \ B
        for s in 1:nA
            D[s, q] = U[antNode[s], s]
        end
        q % 20 == 0 && @printf("  f = %.0f MHz (%d/%d), LU+solve so far %.0f s\n", f / 1e6, q, length(freqs), tLU)
    end
    ts = collect(0:R.dt:R.tMax)
    traces = [2 * real(sum(D[s, q] * exp(im * 2π * freqs[q] * t) for q in eachindex(freqs))) * R.df for t in ts, s in 1:nA]
    Dict("xs" => xs, "zs" => zs, "εr" => εr, "σ" => σ, "antX" => antX, "ts" => ts, "traces" => traces,
        "nodes" => (Nx, Nz), "nFreq" => length(freqs), "secondsLU" => tLU)
end

# ---------------------------------------------------------------- figure (raw wiggles)
let r = radarResult, R = RADAR
    c0 = 0.299792458   # m/ns
    ts = r["ts"] .* 1e9; tr = r["traces"]; antX = r["antX"]
    @printf("  radar: %d × %d nodes, %d frequencies, LU + solves %.0f s\n", r["nodes"]..., r["nFreq"], r["secondsLU"])
    fig = Figure(size=(1100, 900), fontsize=14)
    zMask = (r["zs"] .>= -R.depth) .& (r["zs"] .<= R.air)
    xMask = (r["xs"] .>= 0) .& (r["xs"] .<= R.xLen)
    ax1 = Axis(fig[1, 1:2], title="(a) relative permittivity (pipe: σ = $(Int(R.pipe.σ)) S/m, outlined)",
        xlabel="x (m)", ylabel="z (m)", aspect=DataAspect())
    hm = heatmap!(ax1, r["xs"][xMask], r["zs"][zMask], r["εr"][xMask, zMask], colormap=:viridis)
    θ = range(0, 2π, 100)
    lines!(ax1, R.pipe.x .+ R.pipe.r .* cos.(θ), R.pipe.z .+ R.pipe.r .* sin.(θ), color=:red, linewidth=2)
    scatter!(ax1, antX[1:5:end], fill(R.dx, length(antX[1:5:end])), marker=:dtriangle, color=:white, markersize=8)
    Colorbar(fig[1, 3], hm, label="εr")
    # raw traces and background-removed traces (mean trace subtracted), wiggles
    v = c0 / sqrt(R.soil.εr)
    hyper(xc, zc, rad) = [R.t0 * 1e9 + 2 * (hypot(x - xc, zc) - rad) / v for x in antX]
    for (col, (label, data)) in enumerate((("(b) raw zero-offset traces", tr),
                                         ("(c) mean trace removed (same scale ×10)", 10 .* (tr .- mean(tr, dims=2)))))
        ax = Axis(fig[2, col], title=label, xlabel="antenna x (m)", ylabel="two-way time (ns)", yreversed=true,
            limits=(antX[1] - 0.1, antX[end] + 0.1, 0, R.tMax * 1e9))
        scale = 0.6 * R.dxAnt * 2 / maximum(abs, tr)
        for s in 1:2:length(antX)
            lines!(ax, antX[s] .+ scale .* data[:, s], ts, color=:black, linewidth=0.6)
        end
        if col == 2
            lines!(ax, antX, hyper(R.pipe.x, R.pipe.z, R.pipe.r), color=(:red, 0.6), linestyle=:dash, label="pipe, 2(√(Δx²+z²)−r)/v")
            lines!(ax, antX, hyper(R.void.x, R.void.z, R.void.r), color=(:dodgerblue, 0.6), linestyle=:dash, label="void top")
            axislegend(ax, position=:rb, framevisible=false, labelsize=11)
        end
    end
    rowsize!(fig.layout, 1, Relative(0.32))
    geoSave(fig, "radar_radargram")
end
