# dev/geodynamica_dec2026/stages/ert.jl -- 2.5-D DC resistivity (ERT), dipole-dipole pseudosection
#
# Equation: famousEquation "2p5DresistivityERT" (src/motorsOPT/famousEquations.jl)
#     ∂x(σ ∂x φ̃) + ∂z(σ ∂z φ̃) − k² σ φ̃ = −(I/2) δ(x − xₛ) δ(z)        (cosine transform in y)
#     φ(x, y=0, z) = (2/π) ∫₀^∞ φ̃(k) dk      (trapezoid in ln k, ERT.nk wavenumbers)
# Grid scaled to Δ = 1 (multiply by dx²): k̂ = k dx, f̂ = −I/2 at the source node; materials (σ, s = k̂² σ).
# Free surface ∂zφ = 0 by the method of images: the grid spans z ∈ [−depth, depth] with σ
# mirrored about z = 0 and the source doubled (f̂ = −I at the electrode node). This is exact for
# a flat ground; a vacuum layer (σ = 0, air pinned) does NOT work, because the material is
# Taylor-expanded across the jump and the ground leaks into the pinned air (tested: φ 5-10× too
# small). Outer edges: φ = 0. Electrodes on the z = 0 nodes.
# Outputs: model, pseudosection ρa (dipole-dipole, a, n = 1..nmax), and the homogeneous
# half-space check against ρa = ρ0 (analytic: φ = Iρ/(2πr)).
# Cached: data/dev/geodynamica_dec2026/ert_<hash>.jld2
using Interpolations

ERT = (dx=1.0, xHalf=100.0, depth=80.0,
    ρ0=100.0, blocks=[(name="conductive", ρ=10.0, x=(-20.0, -8.0), z=(-9.0, -3.0)),
                      (name="resistive", ρ=1000.0, x=(8.0, 20.0), z=(-9.0, -3.0))],
    a=4.0, xElec=(-48.0, 48.0), nmax=6, kmin=1e-3, kmax=10.0, nk=30, I=1.0)

ertParams = Dict{String,Any}("stage" => "ert", "codeVersion" => CODE_VERSION["ert"],
    "ert" => merge(ERT, (blocks=[merge(b, (name=String(b.name),)) for b in ERT.blocks],)))
devRedo!("ert", ertParams, GEO_CACHE_DIR, "ert")
ertResult = myProduceOrLoad(ertParams, GEO_CACHE_DIR, "ert") do c
    E = ERT
    xs = collect(-E.xHalf:E.dx:E.xHalf)
    zs = collect(-E.depth:E.dx:E.depth)                      # z up, ground at z = 0, z > 0 = image
    Nx, Nz = length(xs), length(zs)
    Np = Nx * Nz
    LI = LinearIndices((Nx, Nz))
    kz0 = findfirst(==(0.0), zs)
    function sigmaModel(withBlocks)
        σ = fill(1 / E.ρ0, Nx, Nz)
        if withBlocks
            for b in E.blocks, j in 1:Nz, i in 1:Nx
                (b.x[1] <= xs[i] <= b.x[2] && b.z[1] <= -abs(zs[j]) <= b.z[2]) && (σ[i, j] = 1 / b.ρ)
            end
        end
        σ
    end
    pinned = [LI[i, j] for i in 1:Nx, j in 1:Nz if j == Nz || i == 1 || i == Nx || j == 1]
    recipe = geoRecipe("2p5DresistivityERT")
    elecX = collect(E.xElec[1]:E.a:E.xElec[2])
    elecNode = [LI[findfirst(≈(x), xs), kz0] for x in elecX]
    ne = length(elecX)
    # current I at each electrode (all sources at once): f̂ = −I/2, doubled by the image
    F = zeros(Np, ne)
    for (s, p) in enumerate(elecNode)
        F[p, s] = -E.I
    end
    ks = exp.(range(log(E.kmin), log(E.kmax); length=E.nk))
    # trapezoid in ln k of φ̃(k) k, plus ∫₀^{k₁} ≈ φ̃(k₁) k₁
    wts = zeros(E.nk)
    for q in 1:E.nk-1
        h = log(ks[q+1]) - log(ks[q])
        wts[q] += h / 2 * ks[q]; wts[q+1] += h / 2 * ks[q+1]
    end
    wts[1] += ks[1]
    wts .*= 2 / π
    function potentials(σ)
        Φ = zeros(ne, ne)                                       # Φ[receiver electrode, source electrode]
        for (q, k) in enumerate(ks)
            kh = k * E.dx
            op = geoAssemble(recipe, [σ, kh^2 .* σ]; name="ert_k$(q)")      # (σ, s = k̂² σ)
            A, _ = geoPin(op.A, pinned, 1, Np)
            b = op.R * F
            b[pinned, :] .= 0.0                                 # rows = nodes for one field
            U = lu(A) \ b
            Φ .+= wts[q] .* U[elecNode, :]
        end
        Φ
    end
    tHom = @elapsed Φhom = potentials(sigmaModel(false))
    tHet = @elapsed Φhet = potentials(sigmaModel(true))
    @printf("  2.5-D ERT: %d × %d nodes, %d wavenumbers, %d electrodes: homogeneous %.1f s, blocks %.1f s\n",
        Nx, Nz, E.nk, ne, tHom, tHet)
    # dipole-dipole: C2 = e, C1 = e+1, P1 = e+1+n, P2 = e+2+n  (spacing a, K = π n(n+1)(n+2) a)
    rows = NamedTuple[]
    for n in 1:E.nmax, e in 1:ne-(n+2)
        c2, c1, p1, p2 = e, e + 1, e + 1 + n, e + 2 + n
        ΔV(Φ) = (Φ[p1, c1] - Φ[p1, c2]) - (Φ[p2, c1] - Φ[p2, c2])
        K = π * n * (n + 1) * (n + 2) * E.a
        xmid = (elecX[c1] + elecX[p1]) / 2
        ρhom = K * ΔV(Φhom) / E.I
        ρhet = K * ΔV(Φhet) / E.I
        push!(rows, (n=n, x=xmid, ρhom=ρhom, ρhet=ρhet, ρnorm=E.ρ0 * ΔV(Φhet) / ΔV(Φhom)))
    end
    # analytic check of the raw potential: φ(r) = Iρ0/(2πr) along the line from the central electrode
    sMid = cld(ne, 2)
    φnum = Φhom[:, sMid]; r = abs.(elecX .- elecX[sMid])
    Dict("xs" => xs, "zs" => zs, "rho" => 1 ./ sigmaModel(true), "elecX" => elecX, "rows" => rows,
        "phiNum" => φnum, "r" => r, "phiExact" => E.I * E.ρ0 ./ (2π .* r), "ks" => ks,
        "seconds" => tHom + tHet)
end

# ---------------------------------------------------------------- figure
let r = ertResult, E = ERT
    rows = r["rows"]
    fig = Figure(size=(1000, 820), fontsize=14)
    zMask = r["zs"] .<= 0
    ax1 = Axis(fig[1, 1], title="(a) resistivity model (2.5-D, invariant along y)", xlabel="x (m)", ylabel="z (m)",
        limits=(-60, 60, -30, 2))
    hm = heatmap!(ax1, r["xs"], r["zs"][zMask], log10.(r["rho"][:, zMask]), colormap=Reverse(:Spectral), colorrange=(1, 3))
    scatter!(ax1, r["elecX"], zeros(length(r["elecX"])), marker=:dtriangle, color=:black, markersize=9)
    Colorbar(fig[1, 2], hm, label="log₁₀ ρ (Ω m)")
    # pseudosection (plotting depth = n a / 2 convention: pseudo-depth (n+1) a / 2)
    ax2 = Axis(fig[2, 1], title="(b) dipole–dipole apparent resistivity (a = $(Int(E.a)) m, n = 1…$(E.nmax))",
        xlabel="x (m)", ylabel="n", yreversed=true, limits=(-60, 60, 0.4, E.nmax + 0.6))
    xsP = [q.x for q in rows]; ns = [q.n for q in rows]; ρa = [q.ρnorm for q in rows]
    sc = scatter!(ax2, xsP, ns, color=log10.(ρa), colormap=Reverse(:Spectral), colorrange=(1, 3), markersize=26, marker=:rect)
    for (x, n, v) in zip(xsP, ns, ρa)
        text!(ax2, x, n; text=string(round(Int, v)), align=(:center, :center), fontsize=8)
    end
    Colorbar(fig[2, 2], sc, label="log₁₀ ρₐ (Ω m)")
    # homogeneous check
    ax3 = Axis(fig[3, 1], title="(c) homogeneous half-space (ρ₀ = $(Int(E.ρ0)) Ω m): raw OPT3 ρₐ − ρ₀",
        xlabel="x (m)", ylabel="ρₐ / ρ₀ − 1 (%)")
    for n in 1:E.nmax
        sel = [q for q in rows if q.n == n]
        scatterlines!(ax3, [q.x for q in sel], [100 * (q.ρhom / E.ρ0 - 1) for q in sel], label="n = $n", markersize=6)
    end
    axislegend(ax3, position=:rt, nbanks=3, framevisible=false, labelsize=11)
    rowsize!(fig.layout, 3, Relative(0.25))
    geoSave(fig, "ert_pseudosection")
    errs = [100 * abs(q.ρhom / E.ρ0 - 1) for q in rows]
    @printf("  homogeneous half-space: |ρa/ρ0 − 1| max %.2f %%, median %.2f %%\n", maximum(errs), median(errs))
    valid = r["r"] .> 0
    @printf("  raw potential vs Iρ0/(2πr) along the line: max rel. error %.2f %%\n",
        100 * maximum(abs.(r["phiNum"][valid] ./ r["phiExact"][valid] .- 1)))
end
