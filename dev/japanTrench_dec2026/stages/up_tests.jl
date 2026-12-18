# dev/japanTrench_dec2026/stages/up_tests.jl -- validation of src/fluidSolid/fluidSolidUP.jl (pressure in the
# fluid, displacement in the solid), OPT3 "2DsismoFreqIsoHetero" / "3DsismoFreqIsoHetero":
#   (1) closed air channel 10 cm × 9.6 mm (2-D), rigid walls: resonances n c / 2L, NO spurious mode
#       (the displacement description gave a dozen spurious peaks below 1715 Hz);
#   (2) the ocean column of column.jl, Bloch-periodic laterally (plane P wave, slowness p along x), water as p,
#       rock as u, explicit sea-floor rows, vs the exact layered solution: in 2-D (plane strain) and in 3-D.
# v1 (helpers/fluidSolidUP2D.jl, 2-D only) gave: channel 1720 / 3430 Hz; column 2-D uz 8.7 / 2.0 %, ux 3.7 / 2.8 %.
@isdefined(FluidSolidUP) || include(joinpath(@__DIR__, "..", "..", "..", "src", "fluidSolid", "fluidSolidUP.jl")); using .FluidSolidUP
upRecipes = Dict(2 => geoRecipe("2DsismoFreqIsoHetero"), 3 => geoRecipe("3DsismoFreqIsoHetero"))
upAsm(shape) = models -> geoAssemble(upRecipes[length(shape)], [m isa AbstractArray ? m : fill(m, shape) for m in models]; name="up")
UP_DIMS = [parse(Int, d) for d in split(get(ENV, "JTD_UP_DIMS", "2,3"), ",")]

upResult = myProduceOrLoad(Dict{String,Any}("stage" => "up_tests", "codeVersion" => CODE_VERSION["up_tests"], "column" => COL, "dims" => UP_DIMS),
        GEO_CACHE_DIR, "up_tests") do cfg
    out = Dict{String,Any}()
    CI = CartesianIndex
    # ---------------- (1) air channel, 2-D
    let dx = 0.5e-3, L = 0.1, H = 4.8e-3, ρ = 1.2, c = 343.0
        Nx = 1 + round(Int, L / dx); Nz = 1 + round(Int, H / dx); shape = (Nx, Nz)
        Kp, Mp = scalarBlocks(upAsm(shape), shape, 1 / dx^2, 1.0)
        g = UPGrid(n=shape, dx=dx, fluid=trues(shape), solid=falses(shape), ρf=ρ, cf=c, λs=0.0, μs=0.0, ρs=1.0, ηf=0.01)
        for i in 2:Nx-1
            push!(g.rows, (:pNeu, CI(i, 1), CI(0, 1)), (:pNeu, CI(i, Nz), CI(0, -1)))
        end
        for k in 1:Nz
            push!(g.rows, (:pNeu, CI(1, k), CI(1, 0)), (:pNeu, CI(Nx, k), CI(-1, 0)))
        end
        Z = spzeros(2Nx * Nz, 2Nx * Nz)
        b = zeros(ComplexF64, 3Nx * Nz); b[upIndex(g, CI(round(Int, 0.03 / dx) + 1, 3), 1)] = 1.0
        fr = collect(100.0:10.0:3600.0); pm = ComplexF64[]; S = UPSolver()
        t = @elapsed for f in fr
            A, sp = upOperator(g, 2π * f, Kp, Mp, Z, Z); bb = copy(b); bb[sp] .= 0
            push!(pm, upSolve!(S, A, bb)[upIndex(g, CI(1, 3), 1)])
        end
        a = abs.(pm); pk = fr[[i for i in 2:length(a)-1 if a[i] > a[i-1] && a[i] > a[i+1]]]
        @printf("  (1) air channel 10 cm, rigid: peaks (Hz) %s; expected n c/2L = %s; %.1f s\n", join(round.(Int, pk), " "),
            join(round.(Int, (1:2) .* c / (2L)), " "), t)
        out["channel"] = Dict("f" => fr, "p" => pm, "peaks" => pk)
    end
    # ---------------- (2) ocean column, Bloch, 2-D and 3-D
    C = COL
    function stack2(top)
        L = NamedTuple[]
        for (q, l) in enumerate(C.layers)
            bot = q < length(C.layers) ? C.layers[q+1].top : C.mantle.top
            bot > max(l.top, top) && push!(L, (h=bot - max(l.top, top), vp=l.vp, vs=l.vs, ρ=l.ρ))
        end
        L
    end
    for dx in C.dxList
        tag = @sprintf("dx%.0f", dx)
        ex = Dict(m => [exactColumn(stack2(C.h), C.mantle, C.h, m, 2π * f, C.p) for f in C.freqs] for m in (:none, :water))
        out["exact_"*tag] = Dict(String(k) => v for (k, v) in ex)
        for D in UP_DIMS
            num = Dict{Symbol,Any}()
            for mode in (:none, :water)
                zTop = mode == :water ? 0.0 : -C.h
                zs = collect(-C.zBot:dx:zTop); Nz = length(zs); n = C.n; Nx = n + 2
                shape = D == 2 ? (Nx, Nz) : (Nx, Nx, Nz); Np = prod(shape); NF = D + 1
                kSea = findfirst(z -> abs(z + C.h) < 1e-6, zs)
                kOf(I) = I[D]
                ρa = zeros(shape); λa = zeros(shape); μa = zeros(shape); γa = zeros(shape)
                for I in CartesianIndices(shape)
                    d = -zs[kOf(I)]
                    l = d < C.layers[2].top ? C.layers[1] : (d < C.mantle.top ? C.layers[2] : C.mantle)
                    ρa[I] = l.ρ; μa[I] = l.ρ * l.vs^2; λa[I] = l.ρ * (l.vp^2 - 2l.vs^2)
                    if d > C.spongeTop
                        Ls = C.zBot - C.spongeTop
                        γa[I] = 3 * C.mantle.vp * log(1 / C.spongeR) / (2Ls) * ((d - C.spongeTop) / Ls)^2
                    end
                end
                asm = upAsm(shape)
                Ku, Mu, Ru = elasticBlocks(asm, shape, λa ./ dx^2, μa ./ dx^2, ρa)
                _, Mg, _ = elasticBlocks(asm, shape, 0.0, 0.0, ρa .* γa)
                Kp, Mp = scalarBlocks(asm, shape, 1 / dx^2, 1.0)
                fluid = falses(shape); solid = falses(shape)
                for I in CartesianIndices(shape)
                    fluid[I] = mode == :water && kOf(I) >= kSea; solid[I] = kOf(I) <= kSea
                end
                l1 = C.layers[1]
                g = UPGrid(n=shape, dx=dx, fluid=fluid, solid=solid, ρf=C.water.ρ, cf=C.water.vp,
                    λs=l1.ρ * (l1.vp^2 - 2l1.vs^2), μs=l1.ρ * l1.vs^2, ρs=1.0)
                realH = CartesianIndices(ntuple(_ -> 2:Nx-1, D - 1))
                for H in realH
                    push!(g.rows, (:uPin, CI(Tuple(H)..., 1)))
                    if mode == :water
                        push!(g.rows, (:iface, CI(Tuple(H)..., kSea), -1), (:pDir, CI(Tuple(H)..., Nz)))
                    else
                        push!(g.rows, (:free, CI(Tuple(H)..., kSea), -1, 0.0))
                    end
                end
                # Bloch fold of the ghost layers (x: phase e^{∓iωpL}, y: periodic); real unknowns field-blocked
                nH = n^(D - 1); Nr = nH * Nz
                ridx(I) = (I[D] - 1) * nH + (D == 2 ? I[1] - 1 : (I[2] - 2) * n + I[1] - 1)
                fold(i) = i == 1 ? Nx - 1 : (i == Nx ? 2 : i)
                rowsR = [upIndex(g, CI(Tuple(H)..., k), f) for f in 1:NF for k in 1:Nz for H in realH]
                G(z) = exp(-(z + C.zSrc)^2 / (2C.σSrc^2)); dG(z) = -(z + C.zSrc) / C.σSrc^2 * G(z)
                xs = ((1:Nx) .- 2) .* dx
                Iseis = CI(ntuple(_ -> 2, D - 1)..., kSea)
                res = Dict("ux" => ComplexF64[], "uz" => ComplexF64[]); S = UPSolver()
                t = @elapsed for f in C.freqs
                    ω = 2π * f
                    Au = -(ω^2) .* Mu .+ (im * ω) .* Mg .+ Ku
                    A, sp = upOperator(g, ω, Kp, Mp, Ku, Mu; Au=Au)
                    ph = exp(-im * ω * C.p * n * dx)
                    It = Int[]; Jt = Int[]; Vt = ComplexF64[]
                    for fld in 1:NF, I in CartesianIndices(shape)
                        φ = I[1] == 1 ? 1 / ph : (I[1] == Nx ? ph : 1.0 + 0im)
                        J = CI(ntuple(a -> a < D ? fold(I[a]) : I[a], D))
                        push!(It, upIndex(g, I, fld)); push!(Jt, ridx(J) + (fld - 1) * Nr); push!(Vt, φ)
                    end
                    T = sparse(It, Jt, Vt, NF * Np, NF * Nr)
                    F = zeros(ComplexF64, D * Np)
                    for I in CartesianIndices(shape)
                        e = exp(-im * ω * C.p * xs[I[1]]); z = zs[kOf(I)]; p_ = LinearIndices(shape)[I]
                        F[p_] = im * ω * C.p * G(z) * e; F[p_+(D-1)*Np] = -dG(z) * e
                    end
                    b = vcat(zeros(ComplexF64, Np), Ru * F); b[sp] .= 0
                    u = upSolve!(S, sparse(A[rowsR, :] * T), b[rowsR])
                    push!(res["ux"], u[ridx(Iseis)+Nr]); push!(res["uz"], u[ridx(Iseis)+D*Nr])
                end
                @printf("  (2) %dD %s %-5s: %s nodes (%d real unknowns), %d frequencies, %.1f s\n", D, tag, mode, join(shape, " × "), NF * Nr, length(C.freqs), t)
                num[mode] = res
            end
            for (ci, comp) in ((2, "uz"), (1, "ux"))
                exR = [ex[:water][q][ci] / ex[:none][q][ci] for q in eachindex(C.freqs)]
                nuR = num[:water][comp] ./ num[:none][comp]
                err = maximum(abs.(abs.(nuR) .- abs.(exR))) / maximum(abs.(exR))
                @printf("  (2) %dD %s u+P water %s: max | |ratio| − |exact| | / max = %.1f %%\n", D, tag, comp, 100err)
            end
            out[@sprintf("column%dD_%s", D, tag)] = Dict(String(k) => v for (k, v) in num)
        end
    end
    out
end
