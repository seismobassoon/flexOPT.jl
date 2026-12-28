# dev/japanTrench_dec2026/stages/trench.jl -- Japan Trench section with a REAL ocean (water as p, rock as u, the
# sea floor as a cut interface: helpers/fluidSolidCut.jl) vs the same section without water (cut free surface at
# the sea floor). Bathymetry: E-W profile at 38.3°N, 142.2–144.32°E (GMT earth_relief 15″, cached grid of
# data/topoViaGMT, mean of its 6 rows), from 0.7 km water on the forearc to 7.3 km at the trench axis.
# Rock: the 1-D layers of COL by depth below sea level (no slab, no sediments: a demonstration of the water,
# not a model of the trench). Plane P wave from below (sheet at 45 km, horizontal slowness p, eastward, Tukey
# taper inside the lateral sponges); complex frequency ω − iωI (damped wrap-around, sponges helped), time
# traces multiplied back by e^{ωI t}. Sea-floor u: extrapolated along z from the two solid nodes below the floor.
# 2-D (plane strain) at dx 1 and 0.5 km; 3-D strip (4 cells periodic in y, p_y = 0) at dx 1 km must equal the
# 2-D at 1 km (y-invariant geometry): the 3-D cut rows / Γ quadrature on a real bathymetry.
using JLD2, Statistics
@isdefined(CUT_RS) || error("stage trench needs stage cut (CUT_RS)")
haskey(CUT_RS, 3) || (CUT_RS[3] = cutFreqRecipe(3))

TR = (lon=(142.2, 144.32), lat=38.3, zBot=150e3, spongeTop=60e3, spongeX=25e3, R=1e-4,
    zSrc=45e3, σSrc=2.0e3, p=0.06e-3, ωI=log(100) / 256,
    freqs=collect((haskey(ENV, "JTD_TR_KF") ? [parse(Int, k) for k in split(ENV["JTD_TR_KF"], ",")] : (8:38)) ./ 256),
    band=(0.03, 0.045, 0.13, 0.148), recDx=5e3,
    cases=haskey(ENV, "JTD_TR_CASES") ? [(parse(Int, c[1:1]), parse(Float64, c[3:end])) for c in split(ENV["JTD_TR_CASES"], ",")] :
          [(2, 1000.0), (2, 500.0), (3, 1000.0)])   # JTD_TR_CASES="2:1000,3:1000", JTD_TR_KF="8,22,38": subsets (src-move check)

trenchProfile = let t = load(joinpath(@__DIR__, "..", "..", "..", "data", "topoViaGMT", "topoViaGMT_f32ce62e.jld2"))["topo"]
    z = vec(mean(Float64.(t.z), dims=1)); x = collect(Float64.(t.x))
    length(x) != length(z) && (x = (x[1:end-1] .+ x[2:end]) ./ 2)
    (lon=x, z=z)
end
"Sea floor (m, < 0) at x (m east of TR.lon[1]) on 38.3°N, linear in the 15″ profile."
function trenchFloor(x)
    lon = TR.lon[1] + x / (111.19e3 * cosd(TR.lat))
    i = clamp(searchsortedlast(trenchProfile.lon, lon), 1, length(trenchProfile.lon) - 1)
    a = (lon - trenchProfile.lon[i]) / (trenchProfile.lon[i+1] - trenchProfile.lon[i])
    (1 - a) * trenchProfile.z[i] + a * trenchProfile.z[i+1]
end

function trenchRun(D, dx, mode)
    C = COL; L = (TR.lon[2] - TR.lon[1]) * 111.19e3 * cosd(TR.lat)
    xs = collect(0.0:dx:L); Nx = length(xs); zs = collect(-TR.zBot:dx:0.0); Nz = length(zs)
    n = 4; Ny = n + 2
    shape = D == 2 ? (Nx, Nz) : (Nx, Ny, Nz); Np = prod(shape); NF = D + 1; LI = LinearIndices(shape); CI = CartesianIndex
    ax = ntuple(a -> collect(0.0:shape[a]-1), D)
    ls = flexOPT.levelSetFromFunction(r -> (zs[1] + r[D] * dx - trenchFloor(r[1] * dx)) / dx, ax)
    ρa = zeros(shape); λa = zeros(shape); μa = zeros(shape); γa = zeros(shape); γf = zeros(shape)
    Lz = TR.zBot - TR.spongeTop
    for I in CartesianIndices(shape)
        d = -zs[I[D]]; x = xs[I[1]]
        l = d < C.layers[2].top ? C.layers[1] : (d < C.mantle.top ? C.layers[2] : C.mantle)
        ρa[I] = l.ρ; μa[I] = l.ρ * l.vs^2; λa[I] = l.ρ * (l.vp^2 - 2l.vs^2)
        g = 0.0
        d > TR.spongeTop && (g += 3 * C.mantle.vp * log(1 / TR.R) / (2Lz) * ((d - TR.spongeTop) / Lz)^2)
        e = max(TR.spongeX - x, x - (L - TR.spongeX), 0.0)
        e > 0 && (g += 3 * l.vp * log(1 / TR.R) / (2TR.spongeX) * (e / TR.spongeX)^2)
        γa[I] = g
        e > 0 && (γf[I] = 3 * C.water.vp * log(1 / TR.R) / (2TR.spongeX) * (e / TR.spongeX)^2)
    end
    tP = @elapsed P = cutUPParts(CUT_RS[D]..., ls, dx; λ=λa, μ=μa, ρ=ρa, γ=γa, γf=γf, ρf=C.water.ρ, cf=C.water.vp,
        fluid=(mode == :water), maxSteps=8)
    idx(I, f) = LI[I] + (f - 1) * Np
    # boundary: box edges in x and the bottom u = p = 0 (behind the sponges); sea surface p = 0
    special = Int[]
    for I in CartesianIndices(shape)
        if I[1] in (1, Nx) || I[D] == 1
            append!(special, [idx(I, f) for f in 1:NF])
        elseif I[D] == Nz && mode == :water
            push!(special, idx(I, 1))
        end
    end
    # 3-D: periodic in y (ghost layers 1 and Ny folded onto Ny−1 and 2)
    if D == 3
        Nr = Nx * n * Nz
        ridx(I) = ((I[3] - 1) * n + I[2] - 2) * Nx + I[1]
        fold(j) = j == 1 ? Ny - 1 : (j == Ny ? 2 : j)
        It = Int[]; Jt = Int[]
        for fld in 1:NF, I in CartesianIndices(shape)
            push!(It, idx(I, fld)); push!(Jt, ridx(CI(I[1], fold(I[2]), I[3])) + (fld - 1) * Nr)
        end
        T = sparse(It, Jt, ones(ComplexF64, length(It)), NF * Np, NF * Nr)
        rowsR = [idx(CI(i, j, k), f) for f in 1:NF for k in 1:Nz for j in 2:Ny-1 for i in 1:Nx]
    end
    taper = [tukeyX(x, L) for x in xs]
    G(z) = exp(-(z + TR.zSrc)^2 / (2TR.σSrc^2)); dG(z) = -(z + TR.zSrc) / TR.σSrc^2 * G(z)
    recX = collect(TR.spongeX:TR.recDx:L-TR.spongeX)
    recI = [round(Int, x / dx) + 1 for x in recX]
    k0 = [findlast(k -> zs[k] <= trenchFloor(xs[i]) + 1e-9, 1:Nz) for i in recI]
    w1 = [(trenchFloor(xs[i]) - zs[k0[q]]) / dx for (q, i) in enumerate(recI)]
    ux = zeros(ComplexF64, length(recX), length(TR.freqs)); uz = similar(ux); S = UPSolver()
    tS = @elapsed for (q, f) in enumerate(TR.freqs)
        ω = 2π * f - im * TR.ωI
        A, cons = cutUPOperator(P, ω)
        kk = ones(NF * Np); kk[special] .= 0
        A = Diagonal(kk) * A + sparse(special, special, ones(ComplexF64, length(special)), NF * Np, NF * Np)
        F = zeros(ComplexF64, D * Np)
        for I in CartesianIndices(shape)
            e = exp(-im * ω * TR.p * xs[I[1]]) * taper[I[1]]; z = zs[I[D]]; p_ = LI[I]
            F[p_] = im * ω * TR.p * G(z) * e; F[p_+(D-1)*Np] = -dG(z) * e
        end
        b = vcat(zeros(ComplexF64, Np), P.Ru * F); b[special] .= 0; b[cons] .= 0
        b[Np+1:end] .*= repeat(P.solidRows, D)
        if D == 2
            u = upSolve!(S, A, b)
            val = (i, k, fld) -> u[idx(CI(i, k), fld)]
        else
            ur = upSolve!(S, sparse(A[rowsR, :] * T), b[rowsR])
            val = (i, k, fld) -> ur[ridx(CI(i, 2, k))+(fld-1)*Nr]
        end
        for (r, i) in enumerate(recI)
            ux[r, q] = (1 + w1[r]) * val(i, k0[r], 2) - w1[r] * val(i, k0[r] - 1, 2)
            uz[r, q] = (1 + w1[r]) * val(i, k0[r], D + 1) - w1[r] * val(i, k0[r] - 1, D + 1)
        end
    end
    @printf("    %dD %-5s dx %4.0f: %s nodes, parts %.1f s, %d frequencies %.1f s\n", D, mode, dx, join(shape, " × "),
        tP, length(TR.freqs), tS)
    (x=recX, ux=ux, uz=uz, floor=trenchFloor.(recX))
end
function tukeyX(x, L)
    a = TR.spongeX; b = TR.spongeX + 15e3
    x < a || x > L - a ? 0.0 : (x < b ? sin(π / 2 * (x - a) / (b - a))^2 : (x > L - b ? sin(π / 2 * (L - a - x) / (b - a))^2 : 1.0))
end

trenchResult = myProduceOrLoad(Dict{String,Any}("stage" => "trench", "codeVersion" => CODE_VERSION["trench"], "tr" => TR, "column" => COL),
        GEO_CACHE_DIR, "trench") do cfg
    out = Dict{String,Any}()
    for (D, dx) in TR.cases, mode in (:none, :water)
        r = trenchRun(D, dx, mode)
        out[@sprintf("%dD_dx%.0f_%s", D, dx, mode)] = Dict("x" => r.x, "ux" => r.ux, "uz" => r.uz, "floor" => r.floor)
    end
    out
end

# ---------------------------------------------------------------- time traces, checks, record section
function trenchTraces(U)
    f = TR.freqs; df = f[2] - f[1]; T = 1 / df; nt = 1024; dt = T / nt; t = (0:nt-1) .* dt
    b = TR.band
    w(f) = f < b[1] || f > b[4] ? 0.0 : (f < b[2] ? sin(π / 2 * (f - b[1]) / (b[2] - b[1]))^2 :
                                         (f > b[3] ? sin(π / 2 * (b[4] - f) / (b[4] - b[3]))^2 : 1.0))
    tr = zeros(size(U, 1), nt)
    for r in axes(U, 1), (q, fq) in enumerate(f)
        tr[r, :] .+= 2 .* real.(w(fq) .* U[r, q] .* exp.(2π * im * fq .* t)) .* df
    end
    t, tr .* exp.(TR.ωI .* t')
end
haskey(trenchResult, "2D_dx500_water") && length(TR.freqs) > 8 && for comp in ("uz", "ux")
    a = trenchResult["2D_dx1000_water"][comp]; b3 = trenchResult["3D_dx1000_water"][comp]
    c = trenchResult["2D_dx500_water"][comp]
    @printf("  trench %s, water: 3-D strip vs 2-D at 1 km max|Δ|/max = %.2e; 2-D 1 km vs 0.5 km = %.1f %%\n", comp,
        maximum(abs.(b3 .- a)) / maximum(abs.(a)), 100 * maximum(abs.(c .- a)) / maximum(abs.(c)))
end
haskey(trenchResult, "2D_dx500_water") && length(TR.freqs) > 8 && let R = trenchResult, x = R["2D_dx500_water"]["x"] ./ 1e3, fl = R["2D_dx500_water"]["floor"] ./ 1e3
    fig = Figure(size=(1300, 900))
    ax0 = Axis(fig[1, 1:2], ylabel="sea floor (km)", title="Japan Trench, 38.3°N: plane P wave from below (p = 0.06 s/km), sea-floor displacement, 0.03–0.15 Hz, dx 0.5 km (2-D)")
    lines!(ax0, x, fl, color=:black); band!(ax0, x, fl, zero(fl), color=(:dodgerblue, 0.3)); xlims!(ax0, extrema(x)...)
    for (j, comp) in enumerate(("uz", "ux"))
        ax = Axis(fig[2, j], xlabel="time (s)", ylabel="x (km east of 142.2°E)", title="$comp: water (blue) vs no water (black)")
        t, tw = trenchTraces(R["2D_dx500_water"][comp]); _, tn = trenchTraces(R["2D_dx500_none"][comp])
        sc = 2.5 * 5 / maximum(abs.(tn))
        for r in axes(tw, 1)
            lines!(ax, t, x[r] .+ sc .* tn[r, :], color=:black, linewidth=0.8)
            lines!(ax, t, x[r] .+ sc .* tw[r, :], color=:dodgerblue, linewidth=0.8)
        end
        xlims!(ax, 0, 160)
    end
    rowsize!(fig.layout, 1, Relative(0.18))
    geoSave(fig, "trench_section")
end
