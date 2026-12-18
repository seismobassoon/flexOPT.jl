# dev/geodynamica_dec2026/stages/aniso.jl -- elastic waves in a rotated olivine crystal (21 non-zero c_IJ)
#
# Equation: famousEquation "3DsismoTimeAnisoHetero" (src/motorsOPT/famousEquations.jl, one new entry: that is
# all the user writes), OPT3 recipe (data/semiSymbolic, ~3 min once), weak form.
# Medium: single-crystal olivine (Abramson et al. 1997, orthorhombic, 9 constants, ρ = 3.355 g/cm³),
# rotated by Euler angles (z–x–z) ANISO.euler: all 21 c_IJ become non-zero (printed).
# Homogeneous box, Cerjan velocity sponge on all faces, point force along (1,1,1)/√3 with a Ricker
# wavelet, src propagateLinearSystem (predictor–corrector, lumped future predictor).
# Check: group-velocity surfaces from the Christoffel equation (qP, qS1, qS2), r = V_g (t − t0),
# intersected with the three central planes and drawn over the snapshots.
# Grid scaling (Δ = 1 in x, y, z, t): ρ' = 1, c' = (c/ρ)(Δt/Δx)², f' = f Δt²/ρ.
# Cached: data/dev/geodynamica_dec2026/aniso_<hash>.jld2 (central-plane snapshots only)
using .flexOPT: CerjanBoundarySpec, BoundaryConditionSet, getModelPoints, propagateLinearSystem

ANISO = (n=36, pad=6, dx=0.4, f0=2.0, euler=(30.0, 45.0, 60.0), cfl=0.2, tSnap=(0.35, 0.60),
    olivine=(c11=320.5, c22=196.5, c33=233.5, c44=64.0, c55=77.0, c66=78.7, c12=68.2, c13=71.6, c23=76.8), ρ=3.355)

"Voigt 6×6 -> C_ijkl and back."
const VOIGT = [1 6 5; 6 2 4; 5 4 3]
c2C(c) = [c[VOIGT[i, j], VOIGT[k, l]] for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
function C2c(C)
    c = zeros(6, 6)
    for i in 1:3, j in 1:3, k in 1:3, l in 1:3
        c[VOIGT[i, j], VOIGT[k, l]] = C[i, j, k, l]
    end
    c
end
function rotatedOlivine(A)
    o = A.olivine
    c = [o.c11 o.c12 o.c13 0 0 0; o.c12 o.c22 o.c23 0 0 0; o.c13 o.c23 o.c33 0 0 0;
         0 0 0 o.c44 0 0; 0 0 0 0 o.c55 0; 0 0 0 0 0 o.c66]
    Rz(a) = [cosd(a) -sind(a) 0; sind(a) cosd(a) 0; 0 0 1]
    Rx(a) = [1 0 0; 0 cosd(a) -sind(a); 0 sind(a) cosd(a)]
    R = Rz(A.euler[1]) * Rx(A.euler[2]) * Rz(A.euler[3])
    C = c2C(c)
    Cr = [sum(R[i, p] * R[j, q] * R[k, r] * R[l, s] * C[p, q, r, s] for p in 1:3, q in 1:3, r in 1:3, s in 1:3)
          for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
    C2c(Cr), Cr
end

"Group velocities (qP, qS1, qS2) for phase directions on a Fibonacci sphere: Vg_i = C_ijkl g_j g_k n_l / (ρ v)."
function groupVelocities(C, ρ; N=200_000)
    out = [Vector{NTuple{3,Float64}}() for _ in 1:3]
    for q in 0:N-1
        z = 1 - 2(q + 0.5) / N; r = sqrt(1 - z^2); φ = q * π * (3 - sqrt(5))
        n = (r * cos(φ), r * sin(φ), z)
        Γ = [sum(C[i, j, k, l] * n[j] * n[l] for j in 1:3, l in 1:3) / ρ for i in 1:3, k in 1:3]
        E = eigen(Symmetric(Γ))
        for (m, idx) in enumerate((3, 2, 1))                      # largest eigenvalue = qP
            v = sqrt(E.values[idx]); g = E.vectors[:, idx]
            Vg = ntuple(i -> sum(C[i, j, k, l] * g[j] * g[k] * n[l] for j in 1:3, k in 1:3, l in 1:3) / (ρ * v), 3)
            push!(out[m], Vg)
        end
    end
    out
end

c6, Crot = rotatedOlivine(ANISO)
println("  rotated olivine c_IJ (GPa), Euler angles ", ANISO.euler, ":")
for I in 1:6
    println("   ", join([@sprintf("%7.1f", c6[I, J]) for J in 1:6], " "))
end
@printf("  smallest |c_IJ| = %.2f GPa (all 21 non-zero)\n", minimum(abs, [c6[I, J] for I in 1:6 for J in I:6]))

anisoParams = Dict{String,Any}("stage" => "aniso", "codeVersion" => CODE_VERSION["aniso"], "aniso" => ANISO)
devRedo!("aniso", anisoParams, GEO_CACHE_DIR, "aniso")
anisoResult = myProduceOrLoad(anisoParams, GEO_CACHE_DIR, "aniso") do cfg
    A = ANISO
    recipe = geoRecipe("3DsismoTimeAnisoHetero"; timeDomain=true)
    vmax = maximum(sqrt(maximum(eigvals(Symmetric([sum(Crot[i, j, k, l] * n[j] * n[l] for j in 1:3, l in 1:3) / A.ρ
        for i in 1:3, k in 1:3])))) for n in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1) ./ sqrt(3), (1, -1, 0) ./ sqrt(2)))
    dt = A.cfl * A.dx / (sqrt(3) * vmax * 1.05)
    s2 = (dt / A.dx)^2
    n = (A.n, A.n, A.n)
    order = [(1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (2, 2), (2, 3), (2, 4), (2, 5), (2, 6),
             (3, 3), (3, 4), (3, 5), (3, 6), (4, 4), (4, 5), (4, 6), (5, 5), (5, 6), (6, 6)]
    models = vcat([ones(n)], [fill(c6[I, J] / A.ρ * s2, n) for (I, J) in order])
    tm = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
    family = (models=models, modelPoints=getModelPoints(models[1], 3, tm), Δ=(1.0, 1.0, 1.0, 1.0), modelName="anisoOlivine")
    cj = CerjanBoundarySpec((A.pad, A.pad, A.pad), (A.pad, A.pad, A.pad); damping=0.12 / A.pad^2, kind=:velocity)
    tAsm = @elapsed vol = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe,
        "modelFam" => family, "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
        "boundaryConditions" => BoundaryConditionSet(free_surface=nothing, cerjan=cj, material_mask=nothing),
        "representation" => "matrixfree"))["numOperators"])
    Nw = Tuple(vol.spaceShape)
    @printf("  operator: %d × %d × %d nodes (incl. sponge), nnz(A) %.1f M, %.0f s; dt = %.4f s\n",
        Nw..., nnz(vol.A_unknown) / 1e6, tAsm, dt)
    t0 = 1.2 / A.f0
    Nt = round(Int, (t0 + maximum(A.tSnap)) / dt) + 1
    src = zeros(vol.NforcePoints, vol.NForceField, Nt + vol.timePointsUsedForOneStep)
    # point force spread as a Gaussian of width dx (a grid delta leaves an odd-even checkerboard)
    LIw = LinearIndices(Nw); cS = Nw .÷ 2 .+ 1
    gw = [(LIw[(cS .+ d)...], exp(-sum(abs2, d) / 2)) for d in Iterators.product(-2:2, -2:2, -2:2)]
    gsum = sum(last, gw)
    dirF = (1.0, 1.0, 1.0) ./ sqrt(3)
    for k in axes(src, 3)
        t = (k - vol.timePointsUsedForOneStep) * dt
        w = flexOPT.Ricker(t, t0, A.f0) * dt^2 / A.ρ
        for (p, g) in gw, c in 1:3
            src[p, c, k] = w * dirF[c] * g / gsum
        end
    end
    snapSteps = [round(Int, (t0 + τ) / dt) for τ in A.tSnap]
    stride = gcd(snapSteps...)
    tMarch = @elapsed r = propagateLinearSystem(vol, maximum(snapSteps), dt; sourceFull=src, output_stride=stride,
        scheme=:predictor_corrector, predictor_mode=:lumped_future, corrector_iterations=3, residual_stride=100)
    @printf("  %d steps in %.0f s\n", maximum(snapSteps), tMarch)
    c0 = Nw .÷ 2 .+ 1
    snaps = Dict{String,Any}()
    for (q, τ) in enumerate(A.tSnap)
        k = argmin(abs.(r.times .- (t0 + τ)))
        H = selectdim(r.history, 5, k)
        snaps["$(q)"] = Dict("tau" => r.times[k] - t0,
            "xy" => [H[:, :, c0[3], c] for c in 1:3], "xz" => [H[:, c0[2], :, c] for c in 1:3], "yz" => [H[c0[1], :, :, c] for c in 1:3])
    end
    Dict("snaps" => snaps, "Nw" => Nw, "pad" => A.pad, "dt" => dt, "t0" => t0, "seconds" => (assembly=tAsm, march=tMarch),
        "nnz" => nnz(vol.A_unknown))
end

# ---------------------------------------------------------------- figure: |u| on the central planes + Christoffel fronts
let r = anisoResult, A = ANISO
    Nw = r["Nw"]; c0 = Nw .÷ 2 .+ 1
    coord(i) = (i - c0[1]) * A.dx
    xs = [coord(i) for i in 1:Nw[1]]
    Vg = groupVelocities(Crot, A.ρ)
    planes = (("xy", 3, (1, 2), "x (km)", "y (km)"), ("xz", 2, (1, 3), "x (km)", "z (km)"), ("yz", 1, (2, 3), "y (km)", "z (km)"))
    cols = (:white, :orange, :deepskyblue)
    fig = Figure(size=(1300, 860), fontsize=14)
    half = (Nw[1] ÷ 2 - A.pad) * A.dx
    for (row, key) in enumerate(sort(collect(keys(r["snaps"]))))
        s = r["snaps"][key]; τ = s["tau"]
        for (col, (pl, nrm, (a, b), xl, yl)) in enumerate(planes)
            ax = Axis(fig[row, col], aspect=DataAspect(), title=@sprintf("%s plane, t − t₀ = %.2f s", pl, τ),
                xlabel=(row == 2 ? xl : ""), ylabel=(col == 1 ? yl : ""), limits=(-half, half, -half, half))
            U = sqrt.(s[pl][1] .^ 2 .+ s[pl][2] .^ 2 .+ s[pl][3] .^ 2)
            far = [hypot(xs[i], xs[j]) > 1.0 && max(abs(xs[i]), abs(xs[j])) < half for i in eachindex(xs), j in eachindex(xs)]
            heatmap!(ax, xs, xs, U ./ maximum(U[far]), colormap=:inferno, colorrange=(0, 1))
            for m in 1:3
                pts = [(v[a] * τ, v[b] * τ) for v in Vg[m] if abs(v[nrm]) < 0.004 * sqrt(sum(abs2, v))]
                scatter!(ax, first.(pts), last.(pts), color=(cols[m], 0.8), markersize=1.5)
            end
        end
    end
    Legend(fig[1:2, 4], [MarkerElement(color=c, marker=:circle, markersize=10) for c in cols],
        ["qP", "qS1", "qS2"], "Christoffel\ngroup velocity\nfronts", framevisible=false)
    Label(fig[0, 1:4], @sprintf("|u| (normalised per panel by its maximum beyond 1 km from the source) in single-crystal olivine rotated by Euler angles (%.0f°, %.0f°, %.0f°): all 21 cᵢⱼ ≠ 0; OPT3, Δx = %.1f km, f₀ = %.1f Hz, force along (1,1,1)",
        A.euler..., A.dx, A.f0), fontsize=12)
    geoSave(fig, "aniso_olivine_snapshots")
end
