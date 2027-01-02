# dev/notebooksBoundaries/volcano3D.jl -- the 3-D models of SimuKirishima and SimuAso against SPECFEM3D (January 2027)
#   julia -t8 --project=. dev/notebooksBoundaries/volcano3D.jl Kirishima|Aso|synthetic
# The notebooks' own model and relief (NIED / planet1D, GMT), one vertical force under the summit. OPT3 (or OPT5) with the ghost free
# surface σ·n = 0 on the real relief, implicit march (BiCGStab); convFD3 = the same recipe with a delta as test
# function (strong form, three-point collocation), same grid, same ghosts, same march;
# SPECFEM3D on the same nodal model. Raw displacements, no fitting. SimuAso itself only builds the model: the run is new.
# ENV: SCHEMES="OPT3,convFD3,SPECFEM", STRIDE (model nodes per cell), HALF (half-width in cells), DEPTH, PAD (cells), REFLECTION (left by the sponge in theory, 1e-3: larger = softer), POINTS (per median S
# wavelength), VOID (cells above the summit), DURATION (s), ELEMENT, MARGIN (m, SPECFEM3D), TOLERANCE, OUTPUT, SOURCE_DEPTH (cells under the summit, 4; a point
# force is not resolved by the grid within a few cells: 10 to judge 1 %), REFINE (model file of SPECFEM3D, nodes per node, 1),
# SMOOTH (cells, Gaussian on the relief, 0), RELIEF_STRIDE (relief of a coarser grid, 1), FAR (farthest receiver, cells), RECEIVER_DEPTH (cells, 2), UNIFORM=1 (median rock everywhere), SPECFEM_RUNS (folder of the SPECFEM3D runs), LABEL (added to the name of the saved scheme, e.g. _el200), REFERENCE (saved run that the others are compared with, SPECFEM),
# MODEL (JLD2 file of the notebook's model: written if missing, read otherwise, for a machine without NIED files, e.g. stella). OPT7: trial. Each scheme is written as soon as it is finished; SCHEMES="" only compares.
import Pkg
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
Pkg.activate(flexopt_root)
get!(ENV, "FLEXOPT_CPU_RECIPE", "1")
volcano = isempty(ARGS) ? "synthetic" : ARGS[1]
using KernelAbstractions, LinearAlgebra, SparseArrays, Statistics, JLD2, Printf
include(joinpath(flexopt_root, "src", "commonBatchs.jl")); using .commonBatchs
include(joinpath(flexopt_root, "src", "flexOPT.jl")); using .flexOPT
backend = KernelAbstractions.CPU()
foreach(f -> include(joinpath(flexopt_root, "helpers", f)), ("ghostFreeSurface.jl", "surfaceTopography.jl", "cutCellElastic3D.jl", "specfem3DVolume.jl"))
number(name, default) = parse(typeof(default), get(ENV, name, string(default)))

# ---- model of the notebook: axes and relief (m), rho, vp, vs (SI), summit
if volcano == "synthetic"                                     # small test without GMT, NIED and SPECFEM3D
    axisX = collect(-10:10) .* 400.0; axisZ = collect(-16:5) .* 400.0
    relief = [300 + (number("PEAK", 1200.0) - 300) * exp(-(x^2 + y^2) / 2000^2) for x in axisX, y in axisX]
    deep = [max(relief[i, j] - z, 0) for i in eachindex(axisX), j in eachindex(axisX), z in axisZ]
    field(a, b) = a .+ b .* (1 .- exp.(-deep ./ 4000))
    full = (x=axisX, y=axisX, z=axisZ, relief=relief, rho=field(2400.0, 400.0), vp=field(4200.0, 1800.0), vs=field(2400.0, 1000.0))
    defaults = (stride=1, half=10, depth=14, pad=8)
elseif isfile(get(ENV, "MODEL", ""))
    full, defaults = load(ENV["MODEL"], "full", "defaults")
    load(ENV["MODEL"], "volcano") == volcano || error("$(ENV["MODEL"]) is not the model of $volcano")
else
    include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
    include(joinpath(flexopt_root, "src", "GeoPoints.jl")); using .planet1D, .GeoPoints
    key = nied_velocity_source_key(DEFAULT_NIED_VELOCITY_SOURCE[])
    if volcano == "Kirishima"                                 # as SimuKirishima (its first box, 2 km high)
        box = constructLocalBox(GeoPoint(dmsToDecimal(31, 56, 03), dmsToDecimal(130, 51, 42)), 200.0, 200.0, 200.0, -40e3, 40e3, -40e3, 40e3, -40e3, 2e3)
        name = "seismicModel3D_Kirishima_$(join(size(box.allGridsInGeoPoints), 'x'))_d$(box.Δx)_$(box.Δy)_$(box.Δz)_NIED_$key"
        defaults = (stride=2, half=20, depth=18, pad=20)
    elseif volcano == "Aso"                                   # as SimuAso
        box = constructLocalBox(GeoPoint(dmsToDecimal(32, 53, 04), dmsToDecimal(131, 06, 14)), 50.0, 50.0, 50.0, -5e3, 5e3, -5e3, 5e3, -10e3, 2e3)
        name = "seismicModel3D_Aso_NIED_$key"
        defaults = (stride=5, half=20, depth=18, pad=20)
    else
        error("unknown model $volcano")
    end
    model = lazyProduceOrLoad(name, getParamsAndTopo, box.allGridsInGeoPoints, box.effectiveRadii, 0.1; velocity_model=:NIED,
        nied_source=DEFAULT_NIED_VELOCITY_SOURCE[], nied_confidence_max=0.8, nied_outside=:planet1D, nied_low_confidence=:planet1D)
    size(model.ρ) == size(box.allGridsInGeoPoints) || error("the cached model $name has another grid: compute it again")
    C = box.allGridsInCartesian
    full = (x=[p.xyz[1] for p in C[:, 1, 1]], y=[p.xyz[2] for p in C[1, :, 1]], z=[p.xyz[3] for p in C[1, 1, :]],
        relief=boxSurfaceHeight(box; precisionInKm=0.1), rho=model.ρ .* 1e3, vp=model.Vpv .* 1e3, vs=model.Vsv .* 1e3)
    haskey(ENV, "MODEL") && jldsave(ENV["MODEL"]; volcano, full=map(collect, full), defaults)
end

# ---- grid of the solvers: every `stride` nodes, around the summit column
stride, half, depth, pad = number("STRIDE", defaults.stride), number("HALF", defaults.half), number("DEPTH", defaults.depth), number("PAD", defaults.pad)
centre(a) = argmin(abs.(a)); around(a) = (c = centre(a); [i for i in c-half*stride:stride:c+half*stride if checkbounds(Bool, a, i)])
ix, iy = around(full.x), around(full.y); h = (full.x[2] - full.x[1]) * stride
ground = full.relief[ix, iy]
if number("SMOOTH", 0.0) > 0                                  # Gaussian of SMOOTH cells on the relief, for the solvers and SPECFEM3D alike
    bell(n) = (w = [exp(-((i - j) / number("SMOOTH", 0.0))^2 / 2) for i in 1:n, j in 1:n]; w ./ sum(w; dims=2))
    rough = ground; ground = bell(size(rough, 1)) * rough * bell(size(rough, 2))'
    @printf("relief smoothed: changed by at most %.0f m, summit %.0f instead of %.0f m\n", maximum(abs, ground - rough), maximum(ground), maximum(rough))
end
height = surfaceHeight(collect(full.x[ix]), collect(full.y[iy]), ground)
if number("RELIEF_STRIDE", 1) > 1                             # the relief of a coarser grid (every RELIEF_STRIDE cells around the centre), interpolated: same surface, finer grid
    coarse(a) = (c = centre(a); m = stride * number("RELIEF_STRIDE", 1); [i for i in c-(half*stride÷m+1)*m:m:c+(half*stride÷m+1)*m if checkbounds(Bool, a, i)])
    jx, jy = coarse(full.x), coarse(full.y)
    height = surfaceHeight(full.x[jx], full.y[jy], full.relief[jx, jy])
    sampled = ground; ground = [height(a, b) for a in full.x[ix], b in full.y[iy]]
    @printf("relief of every %d cells: differs from the full one by at most %.0f m\n", number("RELIEF_STRIDE", 1), maximum(abs, ground - sampled))
end
# at least VOID cells (OPT3 needs 2, OPT5 3: voidRows.jl) of void above the summit, also where the model of the notebook stops lower; z stays on the model's nodes
fine = full.z[2] - full.z[1]; kTop = ceil(Int, (maximum(ground) + number("VOID", 3.0) * h - full.z[1]) / fine - 1e-6) + 1
kz = reverse(kTop:-stride:max(1, kTop - stride * (depth + ceil(Int, (full.z[1] + (kTop - 1) * fine - minimum(ground)) / h))))
iz = min.(kz, length(full.z)); z = full.z[1] .+ (kz .- 1) .* fine
x, y = full.x[ix], full.y[iy]; z = z[1] .+ h .* (0:length(z)-1); x = x[1] .+ h .* (0:length(x)-1); y = y[1] .+ h .* (0:length(y)-1)
solid = [full.vs[i, j, k] > 0 && full.rho[i, j, k] > 10 && q <= ground[a, b] for (a, i) in enumerate(ix), (b, j) in enumerate(iy), (k, q) in zip(iz, z)]
rho, vp, vs = extendIntoVoid((full.rho[ix, iy, iz], full.vp[ix, iy, iz], full.vs[ix, iy, iz]), solid)      # rock continued above the ground
get(ENV, "UNIFORM", "0") == "1" && ((rho, vp, vs) = map(m -> fill(median(m[solid]), size(m)), (rho, vp, vs)))    # one rock, same relief
frequency = median(vs[solid]) / (number("POINTS", 20.0) * h); delay = 1.5 / frequency
ricker(t) = (a = (π * frequency * (t - delay))^2; (1 - 2a) * exp(-a))
duration = number("DURATION", round(delay + 1.5 / frequency + 1.45 * half * h / (0.85minimum(vs[solid])); digits=1))
force = 1e12                                                   # N
dt = 0.32h / (sqrt(3) * maximum(vp[solid])); steps = ceil(Int, duration / dt)
node(p, q, s) = CartesianIndex(argmin(abs.(x .- p)), argmin(abs.(y .- q)), argmin(abs.(z .- s)))
# nodes, so that nothing is interpolated in flexOPT; receivers at 1.5 to 2.5 cells under the ground
top = Tuple(argmax(ground[2:end-1, 2:end-1])) .+ 1; cx, cy = (length(x) + 1) ÷ 2, (length(y) + 1) ÷ 2
source = node(x[cx], y[cy], height(x[cx], y[cy]) - number("SOURCE_DEPTH", 4.0) * h)
far = number("FAR", half - 2); receivers = [(i = clamp(cx + a, 1, length(x)); j = clamp(cy + b, 1, length(y)); node(x[i], y[j], ground[i, j] - number("RECEIVER_DEPTH", 2.0) * h))
    for (a, b) in ((0, 0), (far ÷ 3, 0), (2far ÷ 3, 0), (far, 0), (-far ÷ 2, 0), (-far, 0), (0, far ÷ 2), (0, far), (0, -far), (far ÷ 2, far ÷ 2), (-far ÷ 2, -far ÷ 2))]
position(I) = (x[I[1]], y[I[2]], z[I[3]])
@printf("top of the grid %.2f cells above the summit\n", (z[end] - maximum(ground)) / h)
@printf("%s: %d x %d x %d nodes of %.0f m, relief %.0f to %.0f m, Vs %.0f to %.0f m/s, f = %.3f Hz, %.1f points per slowest S wavelength, %.1f s, dt %.4f s, %d steps\n",
    volcano, length(x), length(y), length(z), h, extrema(ground)..., extrema(vs[solid])..., frequency, minimum(vs[solid]) / frequency / h, duration, dt, steps)
println("source ", position(source), ", rho at the source ", rho[source])
output = get(ENV, "OUTPUT", joinpath(@__DIR__, "outputs", "volcano3D")); mkpath(output)
file(scheme) = joinpath(output, "$(volcano)_$(scheme).jld2")
save(scheme, times, u, seconds) = (jldsave(file(scheme); times, u, seconds, receivers=position.(receivers), source=position(source), frequency, h, x, y, ground);
    @printf("%s: %.0f s, max|u| %.3e m -> %s\n", scheme, seconds, maximum(abs, u), file(scheme)); flush(stdout))

"CSC of Aᵀ, multiplied by rows on all threads."
struct ByRows; transposed::SparseMatrixCSC{Float64,Int}; end
function ByRows(A::SparseMatrixCSC, label::String)               # entries that are zero to rounding are not multiplied
    T = copy(A'); T = T isa SparseMatrixCSC ? T : sparse(T); before = nnz(T)
    droptol!(T, 1e-15 * maximum(abs, nonzeros(T)))
    println("  $label: $before entries stored, $(nnz(T)) kept"); ByRows(T)
end
function LinearAlgebra.mul!(out::AbstractVector, M::ByRows, v::AbstractVector)
    T = M.transposed; r, a = rowvals(T), nonzeros(T)
    Threads.@threads :static for i in axes(T, 2)
        s = 0.0
        @inbounds @simd for k in nzrange(T, i); s += a[k] * v[r[k]]; end
        out[i] = s
    end
    out
end

"Recipe of the conventional three-point scheme: that of OPT3 with a delta as test function (orderB = -1)."
function conventionalSetup()
    parameters = merge(cutCell3DSetup(; scheme="OPT3").parameters, Dict{String,Any}("orderBtime" => -1, "orderBspace" => -1,
        "supplementaryOrder" => 0, "variationalForm" => :strong))
    cache = Dict{String,Any}(k => v for (k, v) in parameters if k != "recipe_backend"); cache["recipe_cache_version"] = 9
    recipe = myProduceOrLoad(cache, "semiSymbolic", "elastic3D_convFD3") do config
        runtime = Dict{String,Any}(k => v for (k, v) in config if !(k in ("hash_id", "recipe_cache_version")))
        runtime["recipe_backend"] = backend
        flexOPT.makeOPTsemiSymbolic(runtime)
    end
    (; parameters, recipe)
end

function runOPT(scheme)
    strong = scheme == "convFD3"; setup = strong ? conventionalSetup() : cutCell3DSetup(; scheme); reference = median(rho[solid]); c = (dt / h)^2 / reference
    models = [rho ./ reference, c .* rho .* (vp .^ 2 .- 2 .* vs .^ 2), c .* rho .* vs .^ 2]
    cerjan = CerjanBoundarySpec((pad, pad, pad), (pad, pad, 0); damping=spongeDamping(pad, median(vs[solid]) * dt / h; reflection=number("REFLECTION", 1e-3)))
    s = ghostFreeSurface(setup.recipe, setup.parameters, models, (a, b, d) -> d - height(a, b), (x, y, z); cerjan, strong, name="$(volcano)3D")
    NP, NF = s.NpointsSpace, s.NField; n = NP * NF; LI = LinearIndices(Tuple(s.spaceShape)); shift = CartesianIndex(pad, pad, pad)
    at = [LI[I+shift] + (f - 1) * NP for f in 1:3, I in receivers]
    P = cutCell3DPredictorBlocks(s.A_unknown, NF, NP, BitVector(vec(.!s.solid)))
    R = s.R_force[:, [LI[source+shift] + 2NP + (l - 1) * s.NforcePoints * s.NForceField for l in 1:3]]
    sponge = s.sponge
    @printf("%s: %d unknowns, %d entries, %d cut nodes, self-check %.1e\n", scheme, n, nnz(s.A_unknown), length(s.cutNodes), s.selfCheck)
    M, L = s.A_unknown, s.L_known; s = nothing; GC.gc()          # memory: one matrix at a time
    @printf("  peak memory so far %.1f GB, R %s\n", Sys.maxrss() / 1e9, size(R))
    A = ByRows(M, "A"); M = nothing; GC.gc()
    L1 = ByRows(L[:, 1:n], "L1"); L2 = ByRows(L[:, n+1:2n], "L2"); L = nothing; GC.gc()
    old, now, u, b, w = (zeros(n) for _ in 1:5); work = (; (k => zeros(n) for k in (:r, :rhat, :p, :v, :s, :t, :y, :z))...)
    u3 = zeros(steps + 1, 3, length(receivers)); scale = force * dt^2 / (reference * h^3); most = 0; start = time()
    for m in 1:steps
        mul!(b, L1, old); mul!(w, L2, now); b .= .-b .- w
        mul!(b, R, scale .* ricker.(((m - 2):m) .* dt), 1.0, 1.0)
        @. u = 2now - old                                       # first guess
        used, rest = cutCell3DBiCGStab!(u, A, b, P, work; tol=number("TOLERANCE", 1e-8), maxit=200)
        rest < 1e-6 || error("BiCGStab stopped at $rest, step $m"); most = max(most, used)
        flexOPT.applyVelocitySponge!(u, now, sponge, NP, NF)
        old, now, u = now, u, old
        u3[m+1, :, :] .= now[at]
        m % max(5, steps ÷ 10) == 0 && (@printf("  step %d / %d, %d iterations, max|u| %.2e, %.0f s\n", m, steps, used, maximum(abs, now), time() - start); flush(stdout))
    end
    @printf("  at most %d iterations, peak memory %.1f GB\n", most, Sys.maxrss() / 1e9); (0:steps) .* dt, u3
end

for scheme in split(get(ENV, "SCHEMES", volcano == "synthetic" ? "OPT3,convFD3" : "SPECFEM,convFD3,OPT3"), ","; keepempty=false)
    seconds = @elapsed times, u = scheme == "SPECFEM" ?
        specfem3DForce(joinpath(get(ENV, "SPECFEM_RUNS", joinpath(flexopt_root, "data", "specfem3d_benchmarks")), "$(volcano)_force_el$(round(Int, number("ELEMENT", 2h)))m$(get(ENV, "LABEL", ""))"),
            get(ENV, "SPECFEM3D_ROOT", normpath(joinpath(flexopt_root, "..", "othersPackages", "specfem3d"))), (x, y, z), (rho, vp, vs), height;
            source=position(source), force, signal=ricker, receivers=position.(receivers), duration, element=number("ELEMENT", 2h), margin=number("MARGIN", pad * h), refine=number("REFINE", 1)) :
        runOPT(String(scheme))
    save(scheme * get(ENV, "LABEL", ""), collect(times), u, seconds)
end

# ---- raw comparison at the times of each scheme
referenceName = get(ENV, "REFERENCE", isfile(file("SPECFEM")) ? "SPECFEM" : "OPT3")
saved = [m[1] for m in match.(Regex("^$(volcano)_(.+)\\.jld2\$"), readdir(output)) if m !== nothing && m[1] != referenceName]
isfile(file(referenceName)) || (println("no reference run in $output: nothing to compare"); exit())
reference = load(file(referenceName))
if reference["receivers"] == position.(receivers) && reference["frequency"] == frequency
    at(t, u, s) = (k = clamp(searchsortedlast(t, s), 1, length(t) - 1); w = clamp((s - t[k]) / (t[k+1] - t[k]), 0, 1); (1 - w) * u[k] + w * u[k+1])
    for scheme in saved
        d = load(file(scheme)); d["receivers"] == reference["receivers"] && d["frequency"] == frequency || continue
        t = filter(<=(min(duration, last(reference["times"]))), d["times"])
        for (c, label) in enumerate(("ux", "uy", "uz"))
            a = [d["u"][1:length(t), c, r] for r in eachindex(receivers)]; b = [at.(Ref(reference["times"]), Ref(reference["u"][:, c, r]), t) for r in eachindex(receivers)]
            line(f) = join((@sprintf("%7.3f", f(p, q)) for (p, q) in zip(a, b)), " ")
            together(f) = f(reduce(vcat, a), reduce(vcat, b))
            rms(p, q) = norm(p - q) / norm(q); same(p, q) = dot(p, q) / (norm(p) * norm(q)); slope(p, q) = dot(p, q) / dot(q, q)
            @printf("RESULT %s %s %s against %s: all receivers together: correlation %.4f, RMS %.2f %%, amplitude %.3f\n", volcano, scheme, label, referenceName, together(same), 100together(rms), together(slope))
            # main arrival: up to one period after the largest uz of the reference; the rest is the end of the trace
            uzmax = [reference["times"][argmax(abs.(reference["u"][:, 3, r]))] + 1 / frequency for r in eachindex(receivers)]
            part(keep) = 100norm(reduce(vcat, (p .- q)[keep.(t, e)] for (p, q, e) in zip(a, b, uzmax))) / norm(reduce(vcat, b))
            @printf("    of which main arrival %.2f %%, end of the traces %.2f %% (same norm)\n", part(<=), part(>))
            println("    correlation ", line(same), "\n    RMS         ", line(rms), "\n    max|ref|/max ", join((@sprintf("%7.3f", maximum(abs, q) / maximum(abs, reference["u"])) for q in b), " "))
        end
    end
end

# ---- record section: raw displacements, one scale for all traces of a component
using CairoMakie
colours = Dict("SPECFEM" => :black, "OPT3" => :red, "OPT5" => :blue, "OPT7" => :green, "convFD3" => (:gray, 0.8))
figure = Figure(size=(1300, 700))
for (c, label) in enumerate(("ux", "uy", "uz"))
    axis = Axis(figure[1, c]; title="$volcano 3-D, $label (raw)", xlabel="time (s)", ylabel=c == 1 ? "receiver" : "")
    size1 = maximum(abs, reference["u"][:, c, :])
    for scheme in sort([saved; referenceName]; by=s -> findfirst(startswith.(s, ("convFD3", "SPECFEM", "OPT7", "OPT5", "OPT3"))))
        d = load(file(scheme)); d["receivers"] == position.(receivers) && d["frequency"] == frequency || continue
        keep = d["times"] .<= duration
        maximum(abs, d["u"][keep, c, :]) > 5size1 && (println("$scheme $label left out of the figure: too large"); continue)
        for r in eachindex(receivers)
            lines!(axis, d["times"][keep], r .+ 0.8 .* d["u"][keep, c, r] ./ size1; color=colours[match(r"^[A-Za-z0-9]+", scheme).match], linewidth=startswith(scheme, "SPECFEM") ? 2 : 1,
                linestyle=startswith(scheme, "OPT3") ? :dash : :solid, label=r == 1 ? scheme : nothing)
        end
    end
    c == 3 && axislegend(axis; position=:lt)
end
CairoMakie.save(joinpath(output, "$(volcano)_wiggles.png"), figure; px_per_unit=2)
