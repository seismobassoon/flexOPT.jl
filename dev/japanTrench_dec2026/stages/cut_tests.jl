# dev/japanTrench_dec2026/stages/cut_tests.jl -- sea floor as a CUT interface (helpers/fluidSolidCut.jl on
# src/cutCells, extended to frequency recipes on 18 Dec): the 2-D ocean column of column.jl (Bloch-periodic,
# plane P wave of slowness p), water as p, rock as u, with the sea floor η cells BELOW the grid line
# (water depth h + η dx), vs the exact layered solution for that depth. The "none" reference (no water) uses
# the cut free surface at the same depth. Ratios water / none of the sea-floor displacement remove the source.
# η = 1e-6 is the grid-aligned case (the strong :iface rows gave uz 8.7 % / 2.0 % at dx 1 / 0.5 km).
@isdefined(FluidSolidCut) || include(joinpath(@__DIR__, "..", "..", "..", "helpers", "fluidSolidCut.jl")); using .FluidSolidCut
using StaticArrays

CUT = (etas=[parse(Float64, s) for s in split(get(ENV, "JTD_CUT_ETAS", "1e-6,0.3,0.6"), ",")],
    dxList=[parse(Float64, s) for s in split(get(ENV, "JTD_CUT_DX", "1000,500"), ",")],
    dims=[parse(Int, s) for s in split(get(ENV, "JTD_CUT_DIMS", "2"), ",")],
    boundary=Symbol(get(ENV, "JTD_CUT_BOUNDARY", "ghost")))      # ghost (20 Dec 2026) | legacy (sliver aggregation)

"Weak-form frequency recipe (as the time-domain cut-cell runs: weak_operator_optimized) and its CutCellScheme."
function cutFreqRecipe(D)
    P = Dict{String,Any}("famousEquationType" => "$(D)DsismoFreqIsoHetero", "Δ" => ntuple(_ -> 1.0, D),
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 1, "supplementaryOrder" => 2,
        "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1),
        "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=1))
    cacheP = copy(P); cacheP["recipe_cache_version"] = 3; cacheP["recipe_backend_name"] = "CPU"
    recipe = myProduceOrLoad(cacheP, "semiSymbolic", "jtd_cut_$(D)D_weakOPT3") do rc
        runtime = Dict{String,Any}(rc)
        foreach(k -> pop!(runtime, k, nothing), ("hash_id", "recipe_cache_version", "recipe_backend_name"))
        runtime["recipe_backend"] = KernelAbstractions.CPU()
        makeOPTsemiSymbolic(runtime)
    end
    recipe, flexOPT.CutCellScheme(merge(P, Dict{String,Any}("recipe_backend" => KernelAbstractions.CPU())))
end
cutRecipe2, cutScheme2 = cutFreqRecipe(2)
CUT_RS = Dict(2 => (cutRecipe2, cutScheme2))
3 in CUT.dims && (CUT_RS[3] = cutFreqRecipe(3))

"""
2-D Bloch ocean column with the sea floor at depth h + η dx (cut). Returns the sea-floor (ux, uz) per frequency
(interpolated to the floor from the two solid nodes below it).
"""
function cutColumn(C, dx, η, mode; D=2)
    zf = -(C.h + η * dx)
    zs = collect(-C.zBot:dx:0.0); Nz = length(zs); n = C.n; Nx = n + 2
    shape = D == 2 ? (Nx, Nz) : (Nx, Nx, Nz); Np = prod(shape)
    ax = ntuple(a -> collect(0.0:shape[a]-1), D)
    ls = flexOPT.levelSetFromFunction(r -> (zs[1] + r[D] * dx - zf) / dx, ax)   # φ in cells, solid below
    ρa = zeros(shape); λa = zeros(shape); μa = zeros(shape); γa = zeros(shape)
    for I in CartesianIndices(shape)
        d = -zs[I[D]]
        l = d < C.layers[2].top ? C.layers[1] : (d < C.mantle.top ? C.layers[2] : C.mantle)
        ρa[I] = l.ρ; μa[I] = l.ρ * l.vs^2; λa[I] = l.ρ * (l.vp^2 - 2l.vs^2)          # water side: extension of layer 1
        if d > C.spongeTop
            Ls = C.zBot - C.spongeTop
            γa[I] = 3 * C.mantle.vp * log(1 / C.spongeR) / (2Ls) * ((d - C.spongeTop) / Ls)^2
        end
    end
    t0 = @elapsed P = cutUPParts(CUT_RS[D]..., ls, dx; λ=λa, μ=μa, ρ=ρa, γ=γa, ρf=C.water.ρ, cf=C.water.vp,
        fluid=(mode == :water), boundary=CUT.boundary,
        rowMask=[2 <= I[1] <= Nx - 1 for I in CartesianIndices(shape)])   # edge columns are Bloch copies (ghost reduction)
    LI = LinearIndices(shape); idx(I, f) = LI[I] + (f - 1) * Np
    CI = CartesianIndex
    realH = CartesianIndices(ntuple(_ -> 2:Nx-1, D - 1))
    special = Int[]
    for H in realH
        append!(special, [idx(CI(Tuple(H)..., 1), f) for f in 2:D+1])                   # bottom u = 0
        mode == :water && push!(special, idx(CI(Tuple(H)..., Nz), 1))                    # sea surface p = 0
    end
    nH = n^(D - 1); Nr = nH * Nz; NF = D + 1
    ridx(I) = (I[D] - 1) * nH + (D == 2 ? I[1] - 1 : (I[2] - 2) * n + I[1] - 1)
    fold(i) = i == 1 ? Nx - 1 : (i == Nx ? 2 : i)
    rowsR = [idx(CI(Tuple(H)..., k), f) for f in 1:NF for k in 1:Nz for H in realH]
    G(z) = exp(-(z + C.zSrc)^2 / (2C.σSrc^2)); dG(z) = -(z + C.zSrc) / C.σSrc^2 * G(z)
    xs = ((1:Nx) .- 2) .* dx
    k0 = findlast(z -> z <= zf + 1e-9, zs)        # last solid node below the floor
    w1 = (zf - zs[k0]) / dx                         # linear extrapolation from k0−1, k0 to the floor
    ux = ComplexF64[]; uz = ComplexF64[]; S = UPSolver()
    t = @elapsed for f in C.freqs
        ω = 2π * f
        A, cons = cutUPOperator(P, ω)
        Sp = sparse(special, special, ones(ComplexF64, length(special)), NF * Np, NF * Np)
        kk = ones(NF * Np); kk[special] .= 0
        A = Diagonal(kk) * A + Sp
        ph = exp(-im * ω * C.p * n * dx)
        It = Int[]; Jt = Int[]; Vt = ComplexF64[]
        for fld in 1:NF, I in CartesianIndices(shape)
            φ = I[1] == 1 ? 1 / ph : (I[1] == Nx ? ph : 1.0 + 0im)
            J = CI(ntuple(a -> a < D ? fold(I[a]) : I[a], D))
            push!(It, idx(I, fld)); push!(Jt, ridx(J) + (fld - 1) * Nr); push!(Vt, φ)
        end
        T = sparse(It, Jt, Vt, NF * Np, NF * Nr)
        F = zeros(ComplexF64, D * Np)
        for I in CartesianIndices(shape)
            e = exp(-im * ω * C.p * xs[I[1]]); z = zs[I[D]]; p_ = LI[I]
            F[p_] = im * ω * C.p * G(z) * e; F[p_+(D-1)*Np] = -dG(z) * e
        end
        b = vcat(zeros(ComplexF64, Np), P.Ru * F); b[special] .= 0; b[cons] .= 0
        u = upSolve!(S, sparse(A[rowsR, :] * T), b[rowsR])
        val(k, fld) = u[ridx(CI(ntuple(_ -> 2, D - 1)..., k))+(fld-1)*Nr]
        push!(ux, (1 + w1) * val(k0, 2) - w1 * val(k0 - 1, 2)); push!(uz, (1 + w1) * val(k0, D + 1) - w1 * val(k0 - 1, D + 1))
    end
    @printf("    %dD %-5s dx %4.0f η %.2f: %s nodes, parts %.1f s, %d frequencies %.1f s\n", D, mode, dx, η, join(shape, " × "), t0, length(C.freqs), t)
    (ux=ux, uz=uz)
end

cutResult = myProduceOrLoad(Dict{String,Any}("stage" => "cut_tests", "codeVersion" => CODE_VERSION["cut_tests"], "column" => COL, "cut" => CUT),
        GEO_CACHE_DIR, "cut_tests") do cfg
    out = Dict{String,Any}(); C = COL
    function stack2(top)
        L = NamedTuple[]
        for (q, l) in enumerate(C.layers)
            bot = q < length(C.layers) ? C.layers[q+1].top : C.mantle.top
            bot > max(l.top, top) && push!(L, (h=bot - max(l.top, top), vp=l.vp, vs=l.vs, ρ=l.ρ))
        end
        L
    end
    for D in CUT.dims, dx in CUT.dxList, η in CUT.etas
        hh = C.h + η * dx
        ex = Dict(m => [exactColumn(stack2(hh), C.mantle, hh, m, 2π * f, C.p) for f in C.freqs] for m in (:none, :water))
        num = Dict(m => cutColumn(C, dx, η, m; D=D) for m in (:none, :water))
        tag = @sprintf("%dD_dx%.0f_eta%.2f", D, dx, η)
        for (ci, comp) in ((2, :uz), (1, :ux))
            exR = [ex[:water][q][ci] / ex[:none][q][ci] for q in eachindex(C.freqs)]
            nuR = getproperty(num[:water], comp) ./ getproperty(num[:none], comp)
            err = maximum(abs.(abs.(nuR) .- abs.(exR))) / maximum(abs.(exR))
            @printf("  cut sea floor %s %s: max | |ratio| − |exact| | / max = %.1f %%\n", tag, comp, 100err)
            out[tag*"_"*String(comp)] = Dict("num" => nuR, "exact" => exR, "err" => err)
        end
    end
    out
end
