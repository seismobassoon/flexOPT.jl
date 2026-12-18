# dev/asama_dec2026/stages/injection.jl -- STEP 8: predict the injected wavefield from 4 Hi-net stations
#
# Question (Nobu, 10 Dec 2026): from the first wavelets at a few Hi-net stations, can we
# predict the teleseismic wavefield that enters the box, without CMT or source time function,
# in a smooth starting model, and re-predict it at every iteration?
#
# Synthetic test (no inverse crime on the model):
#   "true"   model C (iasp91 + CRUST1.0 + NIED), P sheet with a NON-plane delay surface
#            τ(x, y) = ts + px x + py y + a (x/H)² + b (y/H)²  (the slab bends the wavefront),
#            amplitude A. Recorded at the 4 Hi-net sensors (3 components) = the data.
#   estimate model B (iasp91 + CRUST1.0: no NIED, the "smooth starting model"). The 6 numbers
#            θ = (A, ts, px, py, a, b) are fitted to the first wavelets (t ≤ Tw) of the 4 stations
#            by Gauss-Newton: A in closed form, the 5 delay numbers by finite-difference marches.
#   check    the 36 line receivers (not used in the fit): true vs predicted, raw wiggles; and the
#            estimated injection marched in model C (what a model update would see).
# Everything is linear in the force except the delays; one march ≈ 5 min (tiny case).
# Cached per (model, θ) in data/dev/asama_dec2026 (injmarch_*).

include(joinpath(ASAMA_STAGES, "planewave_sheet.jl"))
include(joinpath(ASAMA_STAGES, "wiggles.jl"))

INJ = (
    trueθ = (A=1.4, ts=0.6, px=0.035, py=-0.040, a=0.45, b=-0.25),   # px, py in s/km; ts, a, b in s
    startθ = (A=1.0, ts=0.0, px=0.0, py=0.0, a=0.0, b=0.0),           # vertical incidence, plane
    trueModel = "C", estimateModel = "B",
    t0 = 1.5 * cfg.period + 2.0,          # s: Ricker centre for τ = 0 (room for negative delays)
    duration = 28.0,                      # s: predictions
    windowAfterPeak = 0.5 * cfg.period,   # s: fit window ends this long after the latest Hi-net peak
    taper = 2.0,                          # s: cosine taper at the end of the window
    steps = (ts=0.1, px=0.004, py=0.004, a=0.1, b=0.1),   # finite-difference steps
    iterations = 4,
)
INJ_KEYS = (:ts, :px, :py, :a, :b)
H = BOX_HALF_WIDTH

"the wave model as model.jl builds vpW, vsW, rhoW (Vs clamp, columns extended upwards), for any of A, B, C"
function injectionModel(name)
    m = models[name]
    vp = copy(m["Vp"]); vs = copy(m["Vs"]); rho = copy(m["ρ"])
    vs[solidModel] .= max.(vs[solidModel], VS_MIN_SOLID)
    vp[solidModel] .= max.(vp[solidModel], VP_OVER_VS_MIN .* vs[solidModel])
    for j in 1:Ny, i in 1:Nx
        k = topSolid[i, j]
        vp[i, j, k+1:end] .= vp[i, j, k]; vs[i, j, k+1:end] .= vs[i, j, k]; rho[i, j, k+1:end] .= rho[i, j, k]
    end
    (vp=vp, vs=vs, rho=rho, hash=string(hash((vp, vs, rho)); base=16))
end
injModels = Dict(n => injectionModel(n) for n in (INJ.trueModel, INJ.estimateModel))
dtInj = COURANT * dx / (sqrt(3) * maximum(maximum(m.vp) for m in values(injModels)) * 1e3)
injSteps = ceil(Int, INJ.duration / dtInj)

# one sheet (geometry only: τ and the r' force pattern are rebuilt from θ)
injSheet = let
    solidBox = [zBox[k] <= surfaceAt(xBox[i], yBox[j]) for i in 1:Nx, j in 1:Ny, k in 1:Nz]
    spec = (type=:P, slowness=0.0, incidence=0.0, azimuth=90.0, period=cfg.period, depth=cfg.sheetDepth, sigmaCells=PW_SIGMA_CELLS)
    sg = planeWaveSheet(xBox, yBox, zBox, solidBox, injModels[INJ.estimateModel].vp, spec;
        inner=BOX_HALF_WIDTH - cfg.sheetTaper, outer=BOX_HALF_WIDTH, dx=dx, halfWidth=BOX_HALF_WIDTH)
    Fr, _ = sheetForcePatterns(sg)
    merge(sg, (Fr=Fr, xq=[xBox[I[1]] for I in sg.idx], yq=[yBox[I[2]] for I in sg.idx]))
end

"delay (s) and its horizontal gradient (s/m) at (x, y) m"
injDelay(θ, x, y) = (θ.ts + θ.px * x / 1e3 + θ.py * y / 1e3 + θ.a * (x / H)^2 + θ.b * (y / H)^2,
    θ.px / 1e3 + 2θ.a * x / H^2, θ.py / 1e3 + 2θ.b * y / H^2)

"the cut-cell system of wave.jl for model `name` (operator cached in data/operators, cut rows ≈ 20 min)"
function injectionSystem(name)
    mdl = injModels[name]
    cutSetup = cutCell3DSetup(; scheme=OPT_SCHEME)
    rhoSI = mdl.rho .* 1e3
    rho0 = median(rhoSI[solidModel])
    scale2 = (dtInj / dx)^2
    modelsOPT = [rhoSI ./ rho0, rhoSI .* ((mdl.vp .* 1e3) .^ 2 .- 2 .* (mdl.vs .* 1e3) .^ 2) ./ rho0 .* scale2,
                 rhoSI .* (mdl.vs .* 1e3) .^ 2 ./ rho0 .* scale2]
    P = CERJAN_CELLS
    padLower = CartesianIndex(P, P, P)
    Nwhole = (Nx + 2P, Ny + 2P, Nz + P)
    cerjanSpec = CerjanBoundarySpec((P, P, P), (P, P, 0); damping=CERJAN_DAMPING)   # kind :velocity (src default)
    timeMarching = cutSetup.recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=modelsOPT, modelPoints=getModelPoints(modelsOPT[1], 3, timeMarching),
        Δ=(1.0, 1.0, 1.0, 1.0), modelName="asamaInj_$(asamaCase)_$(name)_$(mdl.hash)")
    opKey = volumeOperatorKey(cutSetup.parameters, modelsOPT; shape=Nwhole, Δ=family.Δ, cerjan=cerjanSpec,
        modelName=family.modelName, representation="matrixfree")
    volume, opInfo = cachedVolumeOperator(opKey; label="asamaInj_$(OPT_SCHEME)_$(asamaCase)_$(name)") do
        prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}(
            "optRec" => cutSetup.recipe, "modelFam" => family, "absorbingBoundaries" => nothing,
            "maskedRegionInSpace" => nothing,
            "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cerjanSpec, material_mask=nothing),
            "representation" => "matrixfree"))["numOperators"])
    end
    println("  model $name: volume operator ", opInfo.loaded ? "loaded" : "built in $(round(opInfo.seconds)) s"); flush(stdout)
    xw = [xBox[1] + (i - 1 - P) * dx for i in 1:Nwhole[1]]
    yw = [yBox[1] + (j - 1 - P) * dx for j in 1:Nwhole[2]]
    zw = [zBox[1] + (k - 1 - P) * dx for k in 1:Nwhole[3]]
    clampModel(I) = CartesianIndex(clamp(I[1] - P, 1, Nx), clamp(I[2] - P, 1, Ny), clamp(I[3] - P, 1, Nz))
    modelsWhole = [[m[clampModel(I)] for I in CartesianIndices(Nwhole)] for m in modelsOPT]
    hWhole = [surfaceAt(x, y) for x in xw, y in yw]
    levelSet = flexOPT.CutLevelSet([zw[k] - hWhole[i, j] for i in 1:Nwhole[1], j in 1:Nwhole[2], k in 1:Nwhole[3]], (xw, yw, zw))
    LIw = LinearIndices(Nwhole)
    NFP, NFF = volume.NforcePoints, volume.NForceField
    srcCols = Int[]; srcNode = Int[]; srcSlot = Int[]; srcComp = Int[]
    for (q, I) in enumerate(injSheet.idx), s in 1:3, c in 1:3
        push!(srcCols, LIw[I+padLower] + (c - 1) * NFP + (s - 1) * NFP * NFF)
        push!(srcNode, q); push!(srcSlot, s); push!(srcComp, c)
    end
    selfCheckNode = injSheet.idx[argmin([abs(xBox[I[1]]) + abs(yBox[I[2]]) for I in injSheet.idx])] + padLower
    sys = cutCell3DSystem(cutSetup, volume, levelSet, modelsWhole; geometry=GEOMETRY, padLower=padLower,
        Nmodel=(Nx, Ny, Nz), cerjanDamping=flexOPT.operator_cerjan_damping(cerjanSpec),
        selfCheckNode=selfCheckNode, sourceColumns=srcCols)
    volume = nothing; modelsWhole = nothing; GC.gc()
    usable(I) = checkbounds(Bool, sys.solid, I) && (sys.solid[I] || I in sys.extended)
    recNodes = map(receivers) do r
        for shift in 0:16
            nodes, w = cutCell3DTrilinear(xw, yw, zw, (r.x, r.y, r.z - shift * dx / 8))
            all(usable, nodes) && return ([LIw[I] for I in nodes], w)
        end
        error("receiver $(r.name): no usable nodes within 2 dx below the surface")
    end
    (sys=sys, recNodes=recNodes, rho0=rho0, srcNode=srcNode, srcSlot=srcSlot, srcComp=srcComp, name=name)
end

"march of θ in system S for `steps` steps -> receiver displacement (steps+1, 3, nReceivers), cached"
function injectionMarch(S, θ; steps=injSteps)
    params = Dict{String,Any}("stage" => "injmarch", "codeVersion" => CODE_VERSION["injection"],
        "model" => injModels[S.name].hash, "surface" => string(hash(surfH); base=16), "case" => asamaCase,
        "scheme" => OPT_SCHEME, "geometry" => string(GEOMETRY), "cerjan" => (CERJAN_CELLS, CERJAN_DAMPING),
        "dt" => dtInj, "steps" => steps, "t0" => INJ.t0, "θ" => Tuple(round.(collect(values(θ)); digits=6)),
        "sheet" => (cfg.period, cfg.sheetDepth, cfg.sheetTaper, PW_SIGMA_CELLS, PW_AMPLITUDE),
        "receivers" => string(hash([(r.name, r.x, r.y, r.z) for r in receivers]); base=16), "solver" => SOLVER)
    res = myProduceOrLoad(params, ASAMA_CACHE_DIR, "injmarch_$(asamaCase)_$(S.name)") do c
        sys = S.sys; NP = sys.NP
        scale = PW_AMPLITUDE * dtInj^2 / S.rho0
        nq = length(injSheet.W)
        tauq = zeros(nq); Frd = zeros(nq, 3)
        for q in 1:nq
            τ, gx, gy = injDelay(θ, injSheet.xq[q], injSheet.yq[q])
            tauq[q] = τ
            Frd[q, 1] = injSheet.W[q] * gx; Frd[q, 2] = injSheet.W[q] * gy    # P: f = −∇m, r' term
        end
        colA = [θ.A * scale * injSheet.Fr[S.srcNode[m], S.srcComp[m]] for m in eachindex(S.srcNode)]
        colB = [θ.A * scale * Frd[S.srcNode[m], S.srcComp[m]] for m in eachindex(S.srcNode)]
        colTau = [tauq[S.srcNode[m]] for m in eachindex(S.srcNode)]
        force! = (fvals, n) -> begin
            @inbounds for m in eachindex(fvals)
                τ = (n - 3 + S.srcSlot[m]) * dtInj - INJ.t0 - colTau[m]
                fvals[m] = colA[m] * rickerR(τ, injSheet.fPeak) + colB[m] * rickerRd(τ, injSheet.fPeak)
            end
            fvals
        end
        recU = zeros(steps + 1, 3, nReceivers)
        record! = (u, n) -> begin
            @inbounds for k in 1:nReceivers, cc in 1:3
                lps, w = S.recNodes[k]
                acc = 0.0
                for q in eachindex(lps)
                    acc += w[q] * u[lps[q]+(cc-1)*NP]
                end
                recU[n+1, cc, k] = acc
            end
            nothing
        end
        march = cutCell3DMarch(sys, steps, dtInj; forceValues! = force!, onStep! = record!,
            tol=SOLVER.tolerance, maxit=SOLVER.maxIterations)
        @printf("    march %s θ = %s: %.0f s\n", S.name, string(θ), march.marchTime); flush(stdout)
        Dict{String,Any}("recU" => recU, "marchTime" => march.marchTime, "stopped" => march.stopped)
    end
    res["recU"]
end

if get(ENV, "ASAMA_INJ_DRY", "0") == "1"      # cheap check of the fit and the figures: analytic "marches"
    @warn "ASAMA_INJ_DRY=1: analytic traces instead of marches"
    injectionSystem(name) = (name=name,)
    function injectionMarch(S, θ; steps=injSteps)
        U = zeros(steps + 1, 3, nReceivers)
        slow = S.name == INJ.trueModel ? 0.0 : 0.15          # model B arrives 0.15 s later
        for (k, r) in enumerate(receivers), n in 0:steps
            τ = injDelay(θ, r.x, r.y)[1]
            t = n * dtInj - INJ.t0 - τ - 2.0 - slow
            U[n+1, 3, k] = θ.A * rickerR(t, injSheet.fPeak)
            U[n+1, 1, k] = θ.A * 0.3 * rickerRd(t, injSheet.fPeak)
        end
        U
    end
end
injTimes = collect(0:injSteps) .* dtInj
kEW = [k for (k, r) in enumerate(receivers) if r.kind === :lineEW]
kNS = [k for (k, r) in enumerate(receivers) if r.kind === :lineNS]
kHi = [k for (k, r) in enumerate(receivers) if r.kind === :hinet]

# ---------------------------------------------------------------- 1. data: model C, true θ
println("1. data: model $(INJ.trueModel), true injection ", INJ.trueθ); flush(stdout)
Strue = injectionSystem(INJ.trueModel)
Utrue = injectionMarch(Strue, INJ.trueθ)
Strue = nothing; GC.gc()
peakHi = maximum(injTimes[argmax(vec(sum(abs2, Utrue[:, :, k]; dims=2)))] for k in kHi)
Tw = peakHi + INJ.windowAfterPeak
fitSteps = min(injSteps, ceil(Int, (Tw + 0.5) / dtInj))
wwin = [t <= Tw - INJ.taper ? 1.0 : t >= Tw ? 0.0 : 0.5 * (1 + cos(π * (t - Tw + INJ.taper) / INJ.taper)) for t in injTimes[1:fitSteps+1]]
@printf("   fit window: t ≤ %.1f s (latest Hi-net peak %.1f s), %d steps per fit march\n", Tw, peakHi, fitSteps)
dataHi(U) = vcat([wwin .* U[1:fitSteps+1, c, k] for k in kHi for c in 1:3]...)
d = dataHi(Utrue)

# ---------------------------------------------------------------- 2. Gauss-Newton in model B
# Two descriptions of the incoming wave: a plane wave (3 delay numbers, what few stations
# usually allow) and the bent wavefront (5). 4 stations give 4 delays + 4 polarisations.
INJ_VARIANTS = [(name="plane", label="plane wave (ts, px, py)", keys=(:ts, :px, :py), color=:red),
                (name="bent", label="bent wavefront (ts, px, py, a, b)", keys=(:ts, :px, :py, :a, :b), color=:blue)]
# ENV ASAMA_INJ_VARIANTS=plane (comma list) keeps only some; ASAMA_INJ_SKIPC=1 skips the model-C predictions
# (each march is cached by θ, so a restart reuses every march already done)
let keep = split(get(ENV, "ASAMA_INJ_VARIANTS", "plane,bent"), ",")
    filter!(v -> v.name in keep, INJ_VARIANTS)
end
INJ_SKIP_C = get(ENV, "ASAMA_INJ_SKIPC", "0") == "1"
println("2. estimate in model $(INJ.estimateModel) (smooth starting model)"); flush(stdout)
Sest = injectionSystem(INJ.estimateModel)
withA(θ, A) = merge(θ, (A=A,))
"misfit and the best amplitude for the delays of θ (A in closed form)"
function injEval(θ)
    u = dataHi(injectionMarch(Sest, withA(θ, 1.0); steps=fitSteps))
    A = dot(u, d) / dot(u, u)
    r = d .- A .* u
    (misfit=dot(r, r) / dot(d, d), A=A, u=u)
end
function injFit(keys)
    θ = INJ.startθ
    ev = injEval(θ); θ = withA(θ, ev.A)
    history = [(iteration=0, misfit=ev.misfit, θ=θ)]
    @printf("   [%s] iteration 0: misfit %.3f\n", join(keys, ","), ev.misfit)
    for it in 1:INJ.iterations
        J = zeros(length(d), length(keys) + 1)
        J[:, 1] .= ev.u                                         # ∂(A u)/∂A
        for (j, key) in enumerate(keys)
            h = INJ.steps[key]
            θh = merge(withA(θ, 1.0), NamedTuple{(key,)}((getfield(θ, key) + h,)))
            uh = dataHi(injectionMarch(Sest, θh; steps=fitSteps))
            J[:, j+1] .= ev.A .* (uh .- ev.u) ./ h
        end
        r = d .- ev.A .* ev.u
        D = sqrt.(vec(sum(abs2, J; dims=1)))
        Jn = J ./ D'
        δ = ((Jn' * Jn + 1e-3 * I) \ (Jn' * r)) ./ D
        accepted = false
        for halving in 0:2
            s = 0.5^halving
            θnew = merge(θ, NamedTuple{keys}(Tuple(getfield(θ, key) + s * δ[j+1] for (j, key) in enumerate(keys))))
            evNew = injEval(θnew)
            if evNew.misfit < ev.misfit
                θ = withA(θnew, evNew.A); ev = evNew; accepted = true
                break
            end
        end
        push!(history, (iteration=it, misfit=ev.misfit, θ=θ))
        @printf("   [%s] iteration %d: misfit %.4f, θ = %s%s\n", join(keys, ","), it, ev.misfit, string(θ), accepted ? "" : " (no better step)")
        flush(stdout)
        (!accepted || (history[end-1].misfit - ev.misfit) < 0.01 * history[end-1].misfit) && break
    end
    (θ=θ, history=history)
end
fits = Dict(v.name => injFit(v.keys) for v in INJ_VARIANTS)
θstart = withA(INJ.startθ, fits[first(INJ_VARIANTS).name].history[1].θ.A)

# ---------------------------------------------------------------- 3. predictions on all receivers
println("3. predictions"); flush(stdout)
Ustart = injectionMarch(Sest, θstart)
Uest = Dict(v.name => injectionMarch(Sest, fits[v.name].θ) for v in INJ_VARIANTS)
Sest = nothing; GC.gc()
UestC = Dict{String,Any}()
if !INJ_SKIP_C
    Strue = injectionSystem(INJ.trueModel)
    for v in INJ_VARIANTS
        UestC[v.name] = injectionMarch(Strue, fits[v.name].θ)
    end
    Strue = nothing; GC.gc()
end

relMisfit(U, ks) = norm(U[:, :, ks] .- Utrue[:, :, ks]) / norm(Utrue[:, :, ks])
predCases = vcat([("start (vertical plane wave), model B", Ustart)],
    [("$(v.name), model B", Uest[v.name]) for v in INJ_VARIANTS],
    [("$(v.name), model C (model right)", UestC[v.name]) for v in INJ_VARIANTS if haskey(UestC, v.name)])
predRows = [(label, kind, relMisfit(U, ks)) for (label, U) in predCases
    for (kind, ks) in (("Hi-net", kHi), ("lines", vcat(kEW, kNS)))]
for r in predRows
    @printf("   %-38s %-7s misfit %.3f\n", r...)
end

# ---------------------------------------------------------------- figures
outDir = joinpath(DEV_OUTPUT_DIR[], DEV_STEP[]); mkpath(outDir)
θtab(θ) = @sprintf("A %.2f, ts %.2f s, p (%.3f, %.3f) s/km, bend a %.2f s, b %.2f s", θ.A, θ.ts, θ.px, θ.py, θ.a, θ.b)
let
    fig = Figure(size=(1500, 650))
    Label(fig[0, 1:3], "Data = model C (black); fit in the smooth model B: start (gray), plane wave (red), bent wavefront (blue); shaded = not used in the fit"; fontsize=15)
    secs = [receiverComponent(X, kHi, c) for X in (Utrue, Ustart, values(Uest)...) for c in 1:3]
    sc = wiggleScale(1.0, secs...)
    for c in 1:3
        ax = Axis(fig[1, c]; title=("Z (up)", "N", "E")[c], xlabel="time (s)",
            yticks=(1:length(kHi), [receivers[k].name for k in kHi]))
        vspan!(ax, Tw, INJ.duration; color=(:gray, 0.12))
        wiggles!(ax, injTimes, receiverComponent(Ustart, kHi, c), 1:length(kHi); scale=sc, color=:gray60, linewidth=0.8)
        wiggles!(ax, injTimes, receiverComponent(Utrue, kHi, c), 1:length(kHi); scale=sc, color=:black, linewidth=1.6)
        for v in INJ_VARIANTS
            wiggles!(ax, injTimes, receiverComponent(Uest[v.name], kHi, c), 1:length(kHi); scale=sc, color=v.color, linewidth=0.9)
        end
        xlims!(ax, 0, INJ.duration)
    end
    Label(fig[2, 1:3], "true: " * θtab(INJ.trueθ) * join(["\n$(v.name): " * θtab(fits[v.name].θ) for v in INJ_VARIANTS]) *
        "\nstart: " * θtab(θstart); fontsize=13)
    devSave(fig, "injection_hinet_fit")
end
for v in INJ_VARIANTS
    fig = Figure(size=(1500, 950))
    Label(fig[0, 1:3], "$(v.label): prediction on the 40 line receivers NOT used in the fit. True (black, model C), start (gray), estimated injection in model B ($(v.color)), same injection in model C (dashed orange)"; fontsize=14)
    secs = [receiverComponent(X, ks, c) for X in (Utrue, Uest[v.name]) for ks in (kEW, kNS) for c in 1:3]
    sc = wiggleScale(cfg.lineStep / 1e3, secs...)
    compNames = ("vertical (z)", "north (y)", "east (x)")
    for (row, (ks, lab, coord)) in enumerate(((kEW, "E-W line", r -> r.x), (kNS, "N-S line", r -> r.y)))
        offs = [coord(receivers[k]) / 1e3 for k in ks]
        for c in 1:3
            ax = Axis(fig[row, c]; title="$lab, $(compNames[c])", xlabel="time (s)", ylabel=(c == 1 ? "offset (km)" : ""))
            wiggles!(ax, injTimes, receiverComponent(Ustart, ks, c), offs; scale=sc, color=:gray75, linewidth=0.7)
            wiggles!(ax, injTimes, receiverComponent(Utrue, ks, c), offs; scale=sc, color=:black, linewidth=1.6)
            wiggles!(ax, injTimes, receiverComponent(Uest[v.name], ks, c), offs; scale=sc, color=v.color, linewidth=0.9)
            haskey(UestC, v.name) && for k in eachindex(ks)
                lines!(ax, injTimes, offs[k] .+ sc .* receiverComponent(UestC[v.name], ks[k:k], c)[:, 1];
                    color=:orange, linewidth=0.8, linestyle=:dash)
            end
            xlims!(ax, 0, INJ.duration)
        end
    end
    devSave(fig, "injection_lines_$(v.name)")
end
let
    fig = Figure(size=(1500, 900))
    xs = range(-H + cfg.sheetTaper, H - cfg.sheetTaper; length=61); ys = xs
    tauOf(θ) = [injDelay(θ, x, y)[1] for x in xs, y in ys]
    T1 = tauOf(INJ.trueθ)
    for (row, v) in enumerate(INJ_VARIANTS)
        T2 = tauOf(fits[v.name].θ)
        cr = extrema(vcat(vec(T1), vec(T2)))
        for (col, (T, ttl)) in enumerate(((T1, "true delay τ(x, y) (s)"), (T2, "$(v.label)"), (T2 .- T1, "estimated − true (s)")))
            ax = Axis(fig[row, 2col-1]; title=ttl, xlabel="x east (km)", ylabel="y north (km)", aspect=DataAspect())
            hm = heatmap!(ax, xs ./ 1e3, ys ./ 1e3, T; colormap=(col == 3 ? :balance : :viridis),
                colorrange=(col == 3 ? (-1.0, 1.0) : cr))
            contour!(ax, xs ./ 1e3, ys ./ 1e3, T; levels=10, color=(:black, 0.4))
            scatter!(ax, [receivers[k].x / 1e3 for k in kHi], [receivers[k].y / 1e3 for k in kHi]; marker=:utriangle,
                color=:white, strokecolor=:black, strokewidth=1, markersize=14)
            Colorbar(fig[row, 2col], hm)
        end
    end
    devSave(fig, "injection_delay_maps")
end
open(joinpath(outDir, "injection_summary.txt"), "w") do io
    println(io, "true      ", θtab(INJ.trueθ)); println(io, "start     ", θtab(θstart))
    @printf(io, "fit window t <= %.1f s at the %d Hi-net sensors (3 components); data in model %s, fit in model %s\n",
        Tw, length(kHi), INJ.trueModel, INJ.estimateModel)
    for v in INJ_VARIANTS
        println(io, "\n", v.label)
        for h in fits[v.name].history
            @printf(io, "  iteration %d: Hi-net window misfit %.4f  %s\n", h.iteration, h.misfit, θtab(h.θ))
        end
    end
    println(io, "\nrelative misfit, whole trace (0-$(INJ.duration) s), vs the true data")
    for r in predRows
        @printf(io, "  %-38s %-7s %.3f\n", r...)
    end
end
println(read(joinpath(outDir, "injection_summary.txt"), String))
