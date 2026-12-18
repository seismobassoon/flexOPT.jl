# dev/geodynamica_dec2026/stages/insar.jl -- Mogi inflation, InSAR line of sight
#
# Equation: famousEquation "3DelastostaticIsoHetero" (src/motorsOPT/famousEquations.jl)
#     −∇·(C:∇u) = F,  scaled by dx²/μ (grid Δ = 1): λ̂ = λ/μ = 1 (ν = 1/4), μ̂ = 1, F̂ = dx² F / μ.
# Source: isotropic moment M0 δij at depth d, F = −M0 ∇g with g a normalised Gaussian of width
# σ = dx (a grid delta with centred differences is 2.5× too strong two cells away; the Gaussian
# gives the exact far field). ΔV = M0/(λ+2μ).
# Exact fields: full space u = ΔV/(4π) r/r³; half space = Mindlin & Cheng (1950) centre of
# dilatation (`mindlin`, checked: Navier residual ~1e-6, surface traction ~1e-9), which at the
# surface is Mogi: (1−ν) ΔV/π (x, y, d)/R³. Outer faces: Dirichlet with the exact values (a box
# with u = 0 only four source depths wide is far too stiff for a 1/r² static field: −40 %).
#
# Three runs on the same grid (dx = 300 m, box ±6 km):
#   full        buried box, no free surface                     -> operator + source (0.3 %)
#   half        free surface by explicit traction rows (`tractionTopRows`): the grid stops at
#               z = 0, the material is homogeneous up to the surface, and the surface rows are
#               σ·ẑ = 0 with one-sided z-derivatives               -> Mogi within 4 % (12 % at 600 m)
#   halfMirror  the displacement-mirror closure of helpers/greenlandIceWater.jl
#               (:zero_traction_flux, as dev/japanTrench_nov2026) -> ~2× too small: mirroring
#               u (normal even, tangential odd) is not a traction-free condition in statics.
# Panel (a) shows fringes computed from the OPT3 half-space ("half"), not from the analytic field.
# Cached: data/dev/geodynamica_dec2026/insar_<hash>.jld2

INSAR = (dx=parse(Float64, get(ENV, "GEO_INSAR_DX", "300")), half=6_000.0, nAir=2, d=3_000.0, ΔV=4e6,
    closure=:traction_rows,
    mapHalf=12_000.0, mapStep=150.0, incidence=39.0, heading=-12.0, λradar=0.0555)
!@isdefined(GreenlandIceWater) && include(joinpath(flexopt_root, "helpers", "greenlandIceWater.jl"))
using .GreenlandIceWater

"""
Half-space displacement of a centre of dilatation (Mindlin & Cheng 1950), source at depth c,
point (x, y, zDown ≥ 0), Poisson's ratio ν; C = ΔV/(4π). Returns (east, north, up).
"""
function mindlin(x, y, zd, c, ΔV; ν=0.25)
    C = ΔV / (4π)
    R1 = sqrt(x^2 + y^2 + (zd - c)^2); R2 = sqrt(x^2 + y^2 + (zd + c)^2)
    h = 1 / R1^3 + (3 - 4ν) / R2^3 - 6zd * (zd + c) / R2^5
    uzDown = (zd - c) / R1^3 - (3 - 4ν) * (zd + c) / R2^3 - 6zd * (zd + c)^2 / R2^5 + 2zd / R2^3
    (C * x * h, C * y * h, -C * uzDown)
end
"Mogi surface displacement (east, north, up)."
mogi(x, y, d, ΔV; ν=0.25) = mindlin(x, y, 0.0, d, ΔV; ν)
kelvinDilatation(x, y, z, ΔV) = (r = sqrt(x^2 + y^2 + z^2); (ΔV / (4π)) .* (x, y, z) ./ r^3)
"LOS unit vector ground → satellite (east, north, up), right-looking SAR."
losVector(incidence, heading) = (-sind(incidence) * cosd(heading), sind(incidence) * sind(heading), cosd(incidence))

"""
Traction-free rows for a flat top face of the grid (no air): for each interior surface node, the
three OPT3 rows are replaced by σxz = σyz = σzz = 0 in scaled form (μ̂ = 1, λ̂ = lam):
    ∂z ux + ∂x uz = 0,   ∂z uy + ∂y uz = 0,   lam (∂x ux + ∂y uy) + (lam + 2) ∂z uz = 0,
∂z one-sided of second order (3u₀ − 4u₋₁ + u₋₂)/2, ∂x, ∂y centred (grid Δ = 1). The material is
homogeneous right up to the surface, so the interior rows below are the plain OPT3 stencil (no
Taylor expansion of a material jump). Rows: (field, point) interleaved; columns: point + Np (field − 1).
"""
function tractionTopRows(A, Nx, Ny, Nz; lam=1.0)
    Np = Nx * Ny * Nz; LI = LinearIndices((Nx, Ny, Nz))
    col(i, j, k, f) = LI[i, j, k] + (f - 1) * Np
    I = Int[]; J = Int[]; V = Float64[]; rowsT = Int[]
    add!(r, c, v) = (push!(I, r); push!(J, c); push!(V, v))
    k = Nz
    for j in 2:Ny-1, i in 2:Nx-1
        p = LI[i, j, k]
        rx, ry, rz = 3(p - 1) + 1, 3(p - 1) + 2, 3(p - 1) + 3
        append!(rowsT, (rx, ry, rz))
        for (r, f) in ((rx, 1), (ry, 2), (rz, 3))           # ∂z u_f, one-sided
            w = f == 3 ? (lam + 2) : 1.0
            add!(r, col(i, j, k, f), 1.5w); add!(r, col(i, j, k - 1, f), -2.0w); add!(r, col(i, j, k - 2, f), 0.5w)
        end
        add!(rx, col(i + 1, j, k, 3), 0.5); add!(rx, col(i - 1, j, k, 3), -0.5)        # ∂x uz
        add!(ry, col(i, j + 1, k, 3), 0.5); add!(ry, col(i, j - 1, k, 3), -0.5)        # ∂y uz
        add!(rz, col(i + 1, j, k, 1), 0.5lam); add!(rz, col(i - 1, j, k, 1), -0.5lam)  # lam ∂x ux
        add!(rz, col(i, j + 1, k, 2), 0.5lam); add!(rz, col(i, j - 1, k, 2), -0.5lam)  # lam ∂y uy
    end
    keep = ones(size(A, 1)); keep[rowsT] .= 0
    return Diagonal(keep) * A + sparse(I, J, V, size(A)...), rowsT
end

insarParams = Dict{String,Any}("stage" => "insar", "codeVersion" => CODE_VERSION["insar"],
    "insar" => merge(INSAR, (closure=String(INSAR.closure),)))
devRedo!("insar", insarParams, GEO_CACHE_DIR, "insar")
insarResult = myProduceOrLoad(insarParams, GEO_CACHE_DIR, "insar") do cfg
    S = INSAR
    recipe = geoRecipe("3DelastostaticIsoHetero")
    xs = collect(-S.half:S.dx:S.half); Nx = length(xs)
    out = Dict{String,Any}("xs" => xs)
    for case in ("full", "half", "halfMirror")
        isHalf = case != "full"
        trac = case == "half"
        zs = collect(-S.half:S.dx:(isHalf ? (trac ? 0.0 : S.nAir * S.dx) : S.half))      # full: source centred
        zSrc = isHalf ? -S.d : 0.0
        Nz = length(zs); Np = Nx * Nx * Nz; LI = LinearIndices((Nx, Nx, Nz))
        kz0 = isHalf ? findfirst(==(0.0), zs) : Nz
        solid = [k <= kz0 for i in 1:Nx, j in 1:Nx, k in 1:Nz]
        fam = (models=[Float64.(solid), Float64.(solid)], modelPoints=(Nx, Nx, Nz), Δ=(1.0, 1.0, 1.0), modelName="insar_$(case)")
        t = @elapsed vol = prepareLinearSystem(numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe,
            "modelFam" => fam, "absorbingBoundaries" => nothing, "maskedRegionInSpace" => nothing,
            "representation" => "matrixfree"))["numOperators"])
        if isHalf && !trac
            volId = merge(vol, (left_operator=(geometry=(conv=(whole2model=identity,),),),))
            vol = apply_free_surface_3d(volId, solid; prepared_with_matrices=flexOPT._prepared_with_matrices, mode=:zero_traction_flux)
        end
        exact(x, y, z) = isHalf ? mindlin(x, y, -z, S.d, S.ΔV) : kelvinDilatation(x, y, z - zSrc, S.ΔV)
        edge = [LI[i, j, k] for i in 1:Nx, j in 1:Nx, k in 1:Nz
                if (i in (1, Nx) || j in (1, Nx) || k == 1 || (!isHalf && k == Nz)) && zs[k] <= max(0.0, zs[end] * !isHalf)]
        A, pinRows = geoPin(vol.A_unknown, edge, 3, Np)
        tracRows = Int[]
        trac && ((A, tracRows) = tractionTopRows(A, Nx, Nx, Nz; lam=1.0))
        σg = S.dx; M0μ = 3S.ΔV
        F = zeros(3Np)
        for k in 1:Nz, j in 1:Nx, i in 1:Nx
            v = (xs[i], xs[j], zs[k] - zSrc); r2 = sum(abs2, v)
            r2 > (4σg)^2 && continue
            g = exp(-r2 / (2σg^2)) / ((2π)^1.5 * σg^3)
            for c in 1:3
                F[LI[i, j, k]+(c-1)*Np] += M0μ * v[c] / σg^2 * g * S.dx^2
            end
        end
        b = vol.R_force * F
        b[pinRows] .= 0
        b[tracRows] .= 0
        for p in edge
            I = CartesianIndices((Nx, Nx, Nz))[p]
            g = exact(xs[I[1]], xs[I[2]], zs[I[3]])
            for c in 1:3
                b[(p-1)*3+c] = g[c]
            end
        end
        t += @elapsed u = lu(A) \ b
        kObs = isHalf ? kz0 : findfirst(==(-S.d), zs)        # observation plane: surface / 3 km above the source
        out[case] = Dict("uE" => reshape(u[1:Np], Nx, Nx, Nz)[:, :, kObs], "uN" => reshape(u[Np+1:2Np], Nx, Nx, Nz)[:, :, kObs],
            "uU" => reshape(u[2Np+1:3Np], Nx, Nx, Nz)[:, :, kObs], "zObs" => zs[kObs], "zSrc" => zSrc, "seconds" => t,
            "nodes" => (Nx, Nx, Nz))
        @printf("  %s: %d × %d × %d nodes, assembly + LU %.0f s\n", case, Nx, Nx, Nz, t)
    end
    out
end

# ---------------------------------------------------------------- figure
using Interpolations
let r = insarResult, S = INSAR
    xs = r["xs"]; c = cld(length(xs), 2)
    ŝ = losVector(S.incidence, S.heading)
    wrap(φ) = mod.(φ .+ π, 2π) .- π
    phase(l) = wrap(4π .* l ./ S.λradar)                    # motion towards the satellite: positive phase here
    # OPT3 half-space LOS on a 75 m map (bilinear between the grid nodes) vs analytic Mogi
    q = r["half"]
    itp(key) = linear_interpolation((xs, xs), q[key])
    iE, iN, iU = itp("uE"), itp("uN"), itp("uU")
    xm = collect(-S.half:75.0:S.half)
    losNum = [ŝ[1] * iE(x, y) + ŝ[2] * iN(x, y) + ŝ[3] * iU(x, y) for x in xm, y in xm]
    losEx = [sum(ŝ .* mogi(x, y, S.d, S.ΔV)) for x in xm, y in xm]
    losErr = maximum(abs.(losNum .- losEx)) / maximum(abs.(losEx))
    errs = Dict{String,Float64}()
    fig = Figure(size=(1300, 900), fontsize=14)
    for (col, (dat, ttl)) in enumerate(((losNum, "(a) OPT3 half space: wrapped ascending LOS phase"),
                                        (losEx, "(b) analytic Mogi, same geometry")))
        ax = Axis(fig[1, col], title=ttl, xlabel="east (km)", ylabel=(col == 1 ? "north (km)" : ""), aspect=DataAspect())
        hm = heatmap!(ax, xm ./ 1e3, xm ./ 1e3, phase(dat), colormap=:hsv, colorrange=(-π, π))
        col == 2 && Colorbar(fig[1, 3], hm, label="phase (rad); fringe = λ/2 = $(round(100S.λradar/2; digits=2)) cm")
    end
    for (col, case, title) in ((1, "full", "(c) full space, 3 km above the source: OPT3 (dots) vs exact (lines)"),
                               (2, "half", "(d) half space: traction rows (dots), mirror closure (crosses), Mogi (lines)"))
        qq = r[case]
        exf(x) = case == "full" ? kelvinDilatation(x, 0.0, qq["zObs"] - qq["zSrc"], S.ΔV) : mogi(x, 0.0, S.d, S.ΔV)
        xf = range(xs[1], xs[end], 200)
        ax = Axis(fig[2, col], title=title, xlabel="east (km)", ylabel="displacement (cm)")
        for (lab, key, comp, colr) in (("up", "uU", 3, :black), ("east", "uE", 1, :firebrick))
            lines!(ax, xf ./ 1e3, [100exf(x)[comp] for x in xf], color=colr, label=lab)
            scatter!(ax, xs ./ 1e3, 100 .* qq[key][:, c], color=colr, markersize=8)
            case == "half" && scatter!(ax, xs ./ 1e3, 100 .* r["halfMirror"][key][:, c], color=colr, marker=:xcross, markersize=9)
        end
        col == 1 && axislegend(ax, position=:rt, framevisible=false)
        peak = maximum(abs(exf(x)[3]) for x in xs)
        errs[case] = maximum(abs(qq["uU"][i, c] - exf(xs[i])[3]) for i in eachindex(xs)) / peak
        case == "half" && (errs["halfMirror"] = maximum(abs(r["halfMirror"]["uU"][i, c] - exf(xs[i])[3]) for i in eachindex(xs)) / peak)
    end
    @printf("  max |uz OPT3 − exact| / max|uz|: full space %.1f %%, half space traction rows %.1f %%, mirror closure %.1f %%; LOS map %.1f %%\n",
        100errs["full"], 100errs["half"], 100errs["halfMirror"], 100losErr)
    Label(fig[0, 1:3], @sprintf("Mogi source %.0f km deep, ΔV = %.0e m³, ν = 1/4; OPT3 static elasticity, dx = %.0f m, box ±%.0f km with exact Dirichlet values; ascending LOS, incidence %.0f°, heading %.0f°",
        S.d / 1e3, S.ΔV, S.dx, S.half / 1e3, S.incidence, S.heading), fontsize=12)
    geoSave(fig, "insar_mogi")
end
