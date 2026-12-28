# Free surface σ·n = 0 on a plane tilted by 20°, cut by the grid (cut cells + ghost nodes, 2-D elastic, OPT3).
# Exact solution: incident P (or SV) plane wave and its reflected P and SV waves; it is imposed on the nodes near
# the sides of the box and the error is measured on all the others, at 8 and 16 points per S wavelength.
# ω is slightly complex, because at a real ω the box could resonate.
let vp = 3.0, vs = 1.6, equation = "2DsismoTimeIsoHetero"
    ω = 2π * (1 - 0.05im); λ, μ = vp^2 - 2vs^2, vs^2         # ρ = 1
    n = [sind(20), cosd(20)]; t = [n[2], -n[1]]               # outward normal, tangent
    traction(d, k) = λ * sum(k .* d) .* n .+ μ .* (sum(k .* n) .* d .+ sum(d .* n) .* k)
    "Waves (d, k) of u = Σ d exp(-i k·x); p is the slowness along the surface."
    function waves(incident, p)
        qP, qS = sqrt(1 / vp^2 - p^2), sqrt(1 / vs^2 - p^2)
        P(s) = (vp .* (p .* t .+ s * qP .* n), ω .* (p .* t .+ s * qP .* n))
        S(s) = (vs .* (s * qS .* t .- p .* n), ω .* (p .* t .+ s * qS .* n))
        up = incident === :P ? P(1) : S(1)
        a = -[traction(P(-1)...) traction(S(-1)...)] \ traction(up...)
        return [up, (a[1] .* P(-1)[1], P(-1)[2]), (a[2] .* S(-1)[1], S(-1)[2])]
    end
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    parameters = Dict{String,Any}("famousEquationType" => equation, "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
        "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2, "variationalForm" => :weak,
        "taylorInverseMode" => :hierarchical_constrained, "fieldItpl" => itpl, "materItpl" => itpl, "recipe_backend" => KernelAbstractions.CPU())
    recipe2D = redirect_stdout(() -> makeOPTsemiSymbolic(parameters), devnull)
    scheme = redirect_stdout(() -> flexOPT.CutCellScheme(parameters), devnull)
    names = string.(collect(flexOPT.famousEquations(equation)[1].vars))
    margin = 10; selfCheck = NaN; errors = Dict{Any,Float64}()
    for G in (8, 16)
        h = vs / G; dt = 0.3h / vp; N = 2margin + 3G + 1; scale = (dt / h)^2
        x0 = (N + 1) / 2 .+ (0.137, 0.274)                     # a point of the surface, in cells
        φ(p) = n[1] * (p[1] - x0[1]) + n[2] * (p[2] - x0[2])
        axes2 = (collect(1.0:N), collect(1.0:N))
        models = [fill(startswith(v, "ρ") ? 1.0 : startswith(v, "λ") ? λ * scale : startswith(v, "μ") ? μ * scale : error("unknown material $v"), N, N) for v in names]
        system, geometry = redirect_stdout(devnull) do
            family = (models=models, modelPoints=getModelPoints(models[1], 3, true), Δ=(1.0, 1.0, 1.0), modelName="freeSurface2D")
            volume = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe2D, "modelFam" => family,
                "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
                "representation" => "matrixfree"))["numOperators"])
            geometry = flexOPT.CutCellGeometry(flexOPT.levelSetFromFunction(φ, axes2); maxDegree=scheme.maxDegree)
            G == 8 && (selfCheck =
                maximum(values(flexOPT.cutCellSelfCheck(scheme, volume, models, CartesianIndex(N ÷ 2 - 4, N ÷ 2 - 8)))))
            flexOPT.installRows(volume, flexOPT.cutCellRows(scheme, geometry, flexOPT.cutNodes(geometry), models, volume)), geometry
        end
        own = [φ((i, k)) <= 0 for i in 1:N, k in 1:N]
        foot(p) = (d = φ(p); (p .- d .* Tuple(n), Tuple(n), d))
        E, ownIndex = flexOPT.ghostMapElastic(axes2, own, foot, _ -> (λ * scale, μ * scale))
        A, L1, L2 = flexOPT.ghostReducedSystem(system, E, flexOPT.supportRowMask(geometry), 2)
        z = exp(im * ω * dt); K = z .* A .+ L2 .+ L1 ./ z       # steady state of the time marching
        nodes = CartesianIndices(own)[ownIndex]
        side = [any(i -> i <= margin || i > N - margin, Tuple(I)) for I in nodes]
        imposed = findall([side; side]); free = findall(.![side; side])
        for incident in (:P, :S)
            w = waves(incident, 0.12)
            u = [sum(d[c] * exp(-im * sum(k .* h .* (Tuple(I) .- x0))) for (d, k) in w) for I in nodes, c in 1:2][:]
            v = K[free, free] \ -(K[free, imposed] * u[imposed])
            errors[(incident, G)] = norm(v .- u[free]) / norm(u[free])
        end
    end
    checkSmall("cut cells: the row of an uncut node is the volume row", selfCheck, 1e-10)
    for incident in (:P, :S)
        check("free surface at 20°, incident $incident, 16 points/wavelength", errors[(incident, 16)])
        checkOrder("free surface at 20°, incident $incident", order(errors[(incident, 8)], errors[(incident, 16)]), 2; margin=0.5)
    end
end
