# dev/japanTrench_dec2026/stages/column.jl -- ocean column: real water (μ = 0) vs load vs no ocean,
# OPT3 3-D frequency domain on a laterally periodic (Bloch) column, against the exact layered solution.
#
# Equation: famousEquation "3DsismoFreqIsoHetero" (m u − ∇·C∇u = F), scaled as dev/japanTrench_nov2026
# f_ops.jl: m' = ρ/ρ0, λ' = λ/(ρ0 dx²), μ' = μ/(ρ0 dx²), A(ω) = −ω² M + iω Mγ + K (e^{iωt}).
# Water 4 km, crust interfaces at 15.5 and 24.5 km (between nodes for dx = 1 km).
# Column: n × n real nodes laterally + one ghost layer each side, folded back with the Bloch phase
# u(x + L) = u(x) e^{−iωpL} (plane wave of horizontal slowness p along x; periodic in y): for a
# laterally homogeneous stack this IS the exact 3-D plane-wave problem.
# Water: the SAME elastic operator with μ = 0, λ = ρw cw² (displacement formulation): the sea floor
# coupling is then whatever OPT3 does with the μ jump (no special treatment) -- this is the test.
# Surfaces (explicit rows, as dev/geodynamica_dec2026 insar.jl):
#   water top (sea level): p = 0 -> ux = uy = 0 (no horizontal pressure gradient) and λ ∇·u = 0;
#   rock top (no ocean / load): σxz = σyz = 0, σzz − ω² m_load uz = 0 (z up) (m_load = ρw h, vertical only).
# Source: P sheet f = −∇(M0 G(z) e^{−iωpx}) at 45 km in a homogeneous mantle; bottom sponge (mass
# damping) below 60 km. Exact: Knopoff global matrix (port of dev/japanTrench_nov2026/obs1d.py, no Q)
# for a unit upgoing P at the Moho; the source spectrum is removed by SPECTRAL RATIOS to the no-ocean
# run (numeric / numeric vs exact / exact) -- stated in the figure.
# Cached: data/dev/japanTrench_dec2026/column_<hash>.jld2

COL = (dxList=[1.0e3, 0.5e3], n=4, h=4.0e3, p=0.06e-3,
    layers=[(top=0.0, vp=5800.0, vs=3200.0, ρ=2600.0), (top=15.5e3, vp=6800.0, vs=3900.0, ρ=2900.0)],
    mantle=(top=24.5e3, vp=8110.0, vs=4490.0, ρ=3380.0), water=(ρ=1030.0, vp=1500.0),
    zSrc=45e3, σSrc=1.0e3, spongeTop=60e3, zBot=parse(Float64, get(ENV, "JTD_COL_ZBOT", "560e3")), spongeR=1e-4,
    freqs=collect((1:38) ./ 256))

# ---------------------------------------------------------------- exact layered solution (z down)
"Knopoff global matrix, e^{−iωt} (as obs1d.py): (ux, uz down) at the solid top for a unit upgoing P at the half-space top."
function exactColumn(layers, hs, waterH, mode, ω, p; ρw=1030.0, cw=1500.0)
    qa(c) = (q = sqrt(Complex(1 / c^2 - p^2)); imag(q) >= 0 ? q : -q)
    function cols(a, b, ρ, η, ν)
        g = 1 - 2b^2 * p^2
        C = zeros(ComplexF64, 4, 4)
        for (k, q) in enumerate((η, -η))
            C[:, k] = [a * p, a * q, 2ρ * b^2 * a * p * q, ρ * a * g]
        end
        for (k, q) in enumerate((ν, -ν))
            C[:, 2+k] = [b * q, -b * p, ρ * b * g, -2ρ * b^3 * p * q]
        end
        C
    end
    L = vcat(layers, [(h=nothing, vp=hs.vp, vs=hs.vs, ρ=hs.ρ)])
    n = length(L)
    Cs = Matrix{ComplexF64}[]; Ph = Any[]
    for l in L
        η, ν = qa(l.vp), qa(l.vs)
        push!(Cs, cols(l.vp, l.vs, l.ρ, η, ν))
        push!(Ph, l.h === nothing ? nothing : exp.(im * ω .* [η, -η, ν, -ν] .* l.h))
    end
    fluid = mode == :water
    off = fluid ? 2 : 0
    nu = 4(n - 1) + 2 + off
    idx(il, k) = il < n ? off + 4(il - 1) + k : off + 4(n - 1) + (k == 1 ? 1 : 2)
    A = zeros(ComplexF64, nu, nu); rhs = zeros(ComplexF64, nu); r = 0
    if fluid
        qw = qa(cw); E = exp.(im * ω .* [qw, -qw] .* waterH)
        r += 1; A[r, 1] = ρw * cw; A[r, 2] = ρw * cw                        # sea surface szz = 0
        for (row, fl) in ((2, (cw * qw, -cw * qw)), (4, (ρw * cw, ρw * cw)))  # uz, szz continuous
            r += 1; A[r, 1] = fl[1] * E[1]; A[r, 2] = fl[2] * E[2]
            for k in 1:4; A[r, idx(1, k)] -= Cs[1][row, k]; end
        end
        r += 1; for k in 1:4; A[r, idx(1, k)] = Cs[1][3, k]; end         # sxz = 0
    else
        mload = mode == :load ? ρw * waterH : 0.0
        r += 1; for k in 1:4; A[r, idx(1, k)] = Cs[1][3, k]; end
        r += 1; for k in 1:4; A[r, idx(1, k)] = Cs[1][4, k] - im * ω * mload * Cs[1][2, k]; end
    end
    for il in 1:n-1
        for row in 1:4
            r += 1
            for k in 1:4; A[r, idx(il, k)] = Cs[il][row, k] * Ph[il][k]; end
            if il + 1 < n
                for k in 1:4; A[r, idx(il + 1, k)] -= Cs[il+1][row, k]; end
            else
                A[r, idx(n, 1)] -= Cs[n][row, 1]; A[r, idx(n, 3)] -= Cs[n][row, 3]
                rhs[r] += Cs[n][row, 2]                                      # incident upgoing P
            end
        end
    end
    @assert r == nu
    x = A \ rhs
    top = Cs[1] * [x[idx(1, k)] for k in 1:4]
    top[1], top[2]
end

colParams = Dict{String,Any}("stage" => "column", "codeVersion" => CODE_VERSION["column"], "column" => COL)
devRedo!("column", colParams, GEO_CACHE_DIR, "column")
colResult = myProduceOrLoad(colParams, GEO_CACHE_DIR, "column") do cfg
    C = COL
    recipe = geoRecipe("3DsismoFreqIsoHetero")
    out = Dict{String,Any}("freqs" => C.freqs)
    # exact, for the stacks seen by each case (water: interface midway between the last water node and the
    # first rock node, i.e. h − dx/2; rock top cases: surface on the node at −h)
    function stack(top)
        L = NamedTuple[]
        tops = [max(l.top, top) for l in C.layers]
        for (q, l) in enumerate(C.layers)
            bot = q < length(C.layers) ? C.layers[q+1].top : C.mantle.top
            bot > top && push!(L, (h=bot - tops[q], vp=l.vp, vs=l.vs, ρ=l.ρ))
        end
        L
    end
    for dx in C.dxList
        tag = @sprintf("dx%.0f", dx)
        hW = C.h - dx / 2
        ex = Dict{String,Any}()
        for (mode, top, wH) in ((:none, C.h, C.h), (:load, C.h, C.h), (:water, hW, hW), (:waterI, C.h, C.h))
            em = mode == :waterI ? :water : mode
            ex[String(mode)] = [exactColumn(stack(top), C.mantle, wH, em, 2π * f, C.p) for f in C.freqs]
        end
        out["exact_"*tag] = ex
        num = Dict{String,Any}()
        for mode in (:none, :load, :water, :waterI)
            fluidTop = mode in (:water, :waterI)
            twoOps = mode == :waterI
            zTop = fluidTop ? 0.0 : -C.h
            zs = collect(-C.zBot:dx:zTop); Nz = length(zs)
            n = C.n; Nx = n + 2; Np = Nx * Nx * Nz
            LI = LinearIndices((Nx, Nx, Nz))
            ρ = zeros(Nx, Nx, Nz); λ = zeros(Nx, Nx, Nz); μ = zeros(Nx, Nx, Nz); γ = zeros(Nx, Nx, Nz)
            for k in 1:Nz
                d = -zs[k]
                if d < C.h - 1e-6 && !twoOps
                    r_, vp, vs = C.water.ρ, C.water.vp, 0.0
                elseif d < C.layers[2].top
                    l = C.layers[1]; r_, vp, vs = l.ρ, l.vp, l.vs
                elseif d < C.mantle.top
                    l = C.layers[2]; r_, vp, vs = l.ρ, l.vp, l.vs
                else
                    r_, vp, vs = C.mantle.ρ, C.mantle.vp, C.mantle.vs
                end
                ρ[:, :, k] .= r_; μ[:, :, k] .= r_ * vs^2; λ[:, :, k] .= r_ * (vp^2 - 2vs^2)
                if d > C.spongeTop
                    Ls = C.zBot - C.spongeTop
                    γ[:, :, k] .= 3 * C.mantle.vp * log(1 / C.spongeR) / (2Ls) * ((d - C.spongeTop) / Ls)^2
                end
            end
            ρ0 = C.mantle.ρ; s = 1 / (ρ0 * dx^2)
            z0 = zeros(Nx, Nx, Nz)
            M = geoAssemble(recipe, [ρ ./ ρ0, z0, z0]; name="col_M").A
            Mg = geoAssemble(recipe, [ρ .* γ ./ ρ0, z0, z0]; name="col_Mg").A
            kk = geoAssemble(recipe, [z0, λ .* s, μ .* s]; name="col_K"); K = kk.A; Rf = kk.R
            kSea = findfirst(z -> abs(z + C.h) < 1e-6, zs)
            if twoOps
                # region-wise operators: solid material continued upwards (λ, μ, ρ arrays above), water
                # everywhere; each row taken from the operator of its own region, interface rows explicit
                λw = C.water.ρ * C.water.vp^2
                Mw = geoAssemble(recipe, [fill(C.water.ρ / ρ0, Nx, Nx, Nz), z0, z0]; name="col_Mw").A
                Kw = geoAssemble(recipe, [z0, fill(λw * s, Nx, Nx, Nz), z0]; name="col_Kw").A
                λsI, μsI = λ[2, 2, kSea] * s, μ[2, 2, kSea] * s; λwI = λw * s
            end
            real_ = [(i, j) for i in 2:n+1, j in 2:n+1]
            Lx = n * dx
            col(i, j, k, f) = LI[i, j, k] + (f - 1) * Np
            # folding: all-grid unknowns -> real unknowns (Bloch in x, periodic in y)
            realIdx = zeros(Int, Nx, Nx, Nz)
            cnt = 0
            for k in 1:Nz, j in 2:n+1, i in 2:n+1
                cnt += 1; realIdx[i, j, k] = cnt
            end
            Nr = cnt
            fold(i) = i == 1 ? n + 1 : (i == Nx ? 2 : i)
            function Tmat(ω)
                I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
                for k in 1:Nz, j in 1:Nx, i in 1:Nx, f in 1:3
                    ph = i == 1 ? exp(im * ω * C.p * Lx) : (i == Nx ? exp(-im * ω * C.p * Lx) : 1.0 + 0im)
                    push!(I_, col(i, j, k, f)); push!(J_, realIdx[fold(i), fold(j), k] + (f - 1) * Nr); push!(V_, ph)
                end
                sparse(I_, J_, V_, 3Np, 3Nr)
            end
            rowsReal = [3(LI[i, j, k] - 1) + f for k in 1:Nz for j in 2:n+1 for i in 2:n+1 for f in 1:3]
            # order rows like the real unknowns (field-blocked) for a square system
            rowOrder = zeros(Int, 3Nr)
            for k in 1:Nz, j in 2:n+1, i in 2:n+1, f in 1:3
                rowOrder[realIdx[i, j, k]+(f-1)*Nr] = 3(LI[i, j, k] - 1) + f
            end
            kT = Nz
            λt, μt = twoOps ? (C.water.ρ * C.water.vp^2 * s, 0.0) : (λ[2, 2, kT] * s, μ[2, 2, kT] * s)
            mload = mode == :load ? C.water.ρ * C.h / (ρ0 * dx) : 0.0
            # explicit rows from helpers/flatSurfaceRows.jl (top surface; sea-floor interface for waterI)
            intr = (2:n+1, 2:n+1)
            function surfRows(ω)
                kind = fluidTop ? :fluid : :solid
                S, _ = topSurfaceRows((Nx, Nx, Nz), kind, fill(λt, Nx, Nx, Nz), fill(μt, Nx, Nx, Nz); ω=ω, mload=mload, interior=intr)
                twoOps && (S += fluidSolidInterfaceRows((Nx, Nx, Nz), kSea, λsI, μsI, λwI; interior=intr)[1])
                S
            end
            surfMask = falses(3Np)
            for j in 2:n+1, i in 2:n+1, f in 1:3
                surfMask[3(LI[i, j, kT] - 1)+f] = true
                twoOps && (surfMask[3(LI[i, j, kSea] - 1)+f] = true)
            end
            botMask = falses(3Np)
            for j in 1:Nx, i in 1:Nx, f in 1:3
                botMask[3(LI[i, j, 1] - 1)+f] = true
            end
            # source: f = −∇(M0 G(z) e^{−iωpx}) / ρ0 (amplitude arbitrary: ratios only)
            G(z) = exp(-(z + C.zSrc)^2 / (2C.σSrc^2))
            dG(z) = -(z + C.zSrc) / C.σSrc^2 * G(z)
            xs = ((1:Nx) .- 2) .* dx
            res = Dict("ux" => ComplexF64[], "uz" => ComplexF64[])
            t = @elapsed for f in C.freqs
                ω = 2π * f
                A = -(ω^2) .* M .+ (im * ω) .* Mg .+ K
                twoOps && (A = regionRows((Nx, Nx, Nz), A, -(ω^2) .* Mw .+ Kw, kSea))
                keep = ones(3Np); keep[surfMask] .= 0; keep[botMask] .= 0
                A = Diagonal(keep) * A + surfRows(ω)
                bi = findall(botMask)
                A = A + sparse(bi, [ (b - 1) ÷ 3 + 1 + ((b - 1) % 3) * Np for b in bi], ones(length(bi)), 3Np, 3Np)
                T = Tmat(ω)
                Ared = A[rowOrder, :] * T
                F = zeros(ComplexF64, 3Np)
                for k in 1:Nz, j in 1:Nx, i in 1:Nx
                    e = exp(-im * ω * C.p * xs[i])
                    F[LI[i, j, k]] = im * ω * C.p * G(zs[k]) * e / ρ0          # −∂x m
                    F[LI[i, j, k]+2Np] = -dG(zs[k]) * e / ρ0                    # −∂z m
                end
                b = Rf * F
                b[surfMask] .= 0; b[botMask] .= 0
                u = lu(Ared) \ b[rowOrder]
                pr = realIdx[2, 2, kSea]
                uxv = u[pr]; uzv = u[pr+2Nr]
                if mode == :water                                     # uz continuous: midway to the water node above
                    uzv = 0.5 * (uzv + u[realIdx[2, 2, kSea+1]+2Nr])
                end
                push!(res["ux"], uxv); push!(res["uz"], uzv)
            end
            @printf("  %s %-5s: %d × %d × %d nodes (%d unknowns), %d frequencies, %.1f s\n", tag, mode, Nx, Nx, Nz, 3Nr, length(C.freqs), t)
            num[String(mode)] = res
        end
        out["num_"*tag] = num
    end
    out
end

# ---------------------------------------------------------------- figure
let r = colResult, C = COL
    f = r["freqs"]
    fig = Figure(size=(1700, 900), fontsize=13)
    fres = C.water.vp / (4C.h)
    cols = Dict(1.0e3 => :darkorange, 0.5e3 => :black)
    titles = ((1, 1, "uz", "water", "(a) |uz|, water as μ = 0 in one operator"),
              (1, 2, "uz", "waterI", "(b) |uz|, water + explicit sea-floor rows"),
              (1, 3, "uz", "load", "(c) |uz|, ocean as a load"),
              (2, 1, "ux", "water", "(d) |ux|, water as μ = 0 in one operator"),
              (2, 2, "ux", "waterI", "(e) |ux|, water + explicit sea-floor rows"),
              (2, 3, "ux", "load", "(f) |ux|, ocean as a load"))
    for (row, colI, comp, mode, ttl) in titles
        ax = Axis(fig[row, colI], title=ttl, xlabel="frequency (Hz)", ylabel="spectral ratio")
        ci = comp == "ux" ? 1 : 2
        for dx in C.dxList
            tag = @sprintf("dx%.0f", dx)
            e = r["exact_"*tag]; nm = r["num_"*tag]
            exR = [abs(e[mode][q][ci] / e["none"][q][ci]) for q in eachindex(f)]
            nuR = abs.(nm[mode][comp] ./ nm["none"][comp])
            lines!(ax, f, exR, color=cols[dx], linewidth=1.5, label=@sprintf("exact (stack of dx = %.1f km)", dx / 1e3))
            scatter!(ax, f, nuR, color=cols[dx], markersize=7, label=@sprintf("OPT3, dx = %.1f km", dx / 1e3))
        end
        mode != "load" && vlines!(ax, [fres], color=:steelblue, linestyle=:dash)
        row == 1 && colI == 1 && axislegend(ax, position=:lt, labelsize=10, framevisible=false)
    end
    Label(fig[0, 1:3], @sprintf("Ocean column: spectral ratio ocean / no ocean at the sea floor. Water %.1f km over a layered crust, plane P wave p = %.2f s/km; OPT3 3-D frequency domain on a Bloch-periodic column; dashed: c/4h = %.3f Hz",
        C.h / 1e3, C.p * 1e3, fres), fontsize=12)
    geoSave(fig, "ocean_column_ratios")
    for dx in C.dxList
        tag = @sprintf("dx%.0f", dx); e = r["exact_"*tag]; nm = r["num_"*tag]
        for mode in ("water", "waterI", "load"), (ci, comp) in ((2, "uz"), (1, "ux"))
            exR = [e[mode][q][ci] / e["none"][q][ci] for q in eachindex(f)]
            nuR = nm[mode][comp] ./ nm["none"][comp]
            err = maximum(abs.(abs.(nuR) .- abs.(exR))) / maximum(abs.(exR))
            @printf("  %s %-6s %s: max | |ratio OPT3| − |ratio exact| | / max|ratio| = %.1f %%\n", tag, mode, comp, 100err)
        end
    end
end
