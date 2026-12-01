# application/Playground/models.jl — built-in models and pictures-as-models (Claude-authored)
#
# A model is a matrix of the physical property (velocity in km/s for waves; reused as the
# diffusivity for heat), NaN where there is no medium, plus its size in km, a default source,
# default receivers and default edges. Models are stored at their own resolution and
# resampled to the grid chosen with the slider.

module PlaygroundModels

using FileIO, Colors

export PGModel, resampleModel, resampleArray, modelLibrary, pictureModel, listPictures

struct PGModel
    name::String
    values::Matrix{Float64}                  # (nx0, nz0), x along the first index, z downwards
    width::Float64                           # km
    depth::Float64                           # km
    vrange::Tuple{Float64,Float64}           # colour scale, brush range and stability limit
    src::Tuple{Float64,Float64}              # (x, z) km
    recs::Vector{Tuple{Float64,Float64}}     # (x, z) km
    edges::Symbol                            # :open, :walls or :freetop
    vp::Union{Nothing,Matrix{Float64}}       # elastic: P speed if `values` is not it (PREM S model)
    vs::Union{Nothing,Matrix{Float64}}       # elastic: S speed (else Vp/√3, fluid where Vp ≤ 1.6)
end
PGModel(name, values, width, depth, vrange, src, recs, edges) =
    PGModel(name, values, width, depth, vrange, src, recs, edges, nothing, nothing)

"Nearest-neighbour resampling to `N` points across. Returns (values, h)."
resampleModel(m::PGModel, N::Int) = resampleArray(m, m.values, N)

function resampleArray(m::PGModel, A::AbstractMatrix, N::Int)
    nx0, nz0 = size(A)
    h = m.width / N
    nx = N
    nz = max(10, round(Int, m.depth / h))
    out = Matrix{Float64}(undef, nx, nz)
    for j in 1:nz, i in 1:nx
        i0 = clamp(floor(Int, (i - 0.5) * nx0 / nx) + 1, 1, nx0)
        j0 = clamp(floor(Int, (j - 0.5) * nz0 / nz) + 1, 1, nz0)
        out[i, j] = A[i0, j0]
    end
    return out, h
end

# ------------------------------------------------------------------ simple shapes
function gridModel(f, name, W, D; n = 400, vrange, src, recs, edges = :open)
    nx = n; nz = round(Int, n * D / W)
    v = [f((i - 0.5) * W / nx, (j - 0.5) * D / nz) for i in 1:nx, j in 1:nz]
    PGModel(name, v, W, D, vrange, src, recs, edges)
end

homogeneous() = gridModel((x, z) -> 2.0, "Empty box (same rock everywhere)", 10.0, 7.0;
    vrange = (1.0, 4.0), src = (3.0, 3.5), recs = [(5.0, 3.5), (6.5, 3.5), (8.0, 3.5)])

twoLayers() = gridModel((x, z) -> z < 3.0 ? 2.0 : 3.5, "Two layers (soft on top of hard)", 10.0, 7.0;
    vrange = (1.5, 4.0), src = (3.0, 1.5), recs = [(x, 0.3) for x in 4.0:1.0:9.0], edges = :freetop)

lens() = gridModel((x, z) -> (x - 5.0)^2 + (z - 3.5)^2 < 1.5^2 ? 1.8 : 3.0,
    "Slow lens (waves get focused)", 10.0, 7.0;
    vrange = (1.5, 4.0), src = (1.0, 3.5), recs = [(9.0, z) for z in 2.5:0.5:4.5])

function marmousi(dir)
    img = load(joinpath(dir, "models", "marmousi_vp_1.5-5.5kms.png"))   # 8-bit, water on top
    g = Float64.(gray.(convert.(Gray, img)))                           # rows = z, cols = x
    v = permutedims(1.5 .+ 4.0 .* g)                                   # (nx, nz)
    W = 8.0; D = W * size(v, 2) / size(v, 1)
    PGModel("Marmousi (oil exploration model)", v, W, D, (1.5, 5.5), (W / 2, 0.25),
            [(x, 0.25) for x in 1.0:1.5:7.0], :freetop)
end

# ------------------------------------------------------------------ planets (from dataInput/model/)
# DSM .psv.model: per zone 6 lines (rmin rmax ρ0..ρ3 / Vpv / Vph / Vsv / Vsh / η Qμ Qκ), cubic
# polynomials in r/R with R the outer radius. A first line with a single number (nzone), comments,
# the final "end" and zero-thickness zones are skipped.
function readDSM(path)
    nums = Vector{Float64}[]
    for l in eachline(path)
        l = strip(l)
        (isempty(l) || startswith(l, "#")) && continue
        v = tryparse.(Float64, split(l))
        any(isnothing, v) && continue                     # "12 nzone", "end"
        push!(nums, Float64.(v))
    end
    !isempty(nums) && length(nums[1]) == 1 && popfirst!(nums)
    zones = NamedTuple[]
    for k in 1:6:length(nums)-5
        hdr = nums[k]
        push!(zones, (rmin = hdr[1], rmax = hdr[2], vpv = nums[k+1][1:4], vph = nums[k+2][1:4],
                      vsv = nums[k+3][1:4], vsh = nums[k+4][1:4]))
    end
    return zones
end
readPREM(path) = readDSM(path)

poly(c, x) = c[1] + c[2] * x + c[3] * x^2 + c[4] * x^3

"""
Isotropic average (Vpv+Vph)/2 or (Vsv+Vsh)/2 at radius r (km). The outermost 1 % of the radius
takes the layer found at 0.99 R: a 1-km regolith cannot be seen on a 20-km grid and would only
slow the source down.
"""
function planetValue(zones, r, wave::Symbol)
    R = zones[end].rmax
    rr = min(r, 0.99R); x = r / R
    for z in zones
        if z.rmax > z.rmin && z.rmin <= rr <= z.rmax
            return wave == :P ? (poly(z.vpv, x) + poly(z.vph, x)) / 2 : (poly(z.vsv, x) + poly(z.vsh, x)) / 2
        end
    end
    return NaN
end
premValue(zones, r, wave::Symbol) = planetValue(zones, r, wave)

const PLANETFILES = Dict(:earth => ("earth", "PREM.psv.model", "Earth (PREM)"),        # Dziewonski & Anderson 1981
                         :moon => ("moon", "vprem.psv.model", "Moon (VPREMOON)"),       # Garcia et al. 2011
                         :mars => ("mars", "TAYAKr.psv.model", "Mars (TAYAK)"))         # Khan et al. 2016
planetPath(dir, p) = joinpath(dir, "..", "..", "dataInput", "model", PLANETFILES[p][1], PLANETFILES[p][2])

function planetDisk(dir, planet::Symbol, wave::Symbol)
    zones = readDSM(planetPath(dir, planet))
    R = zones[end].rmax; margin = 0.04R
    W = 2R + 2margin
    n = 700
    v = fill(NaN, n, n); vpM = fill(NaN, n, n); vsM = fill(NaN, n, n)
    for j in 1:n, i in 1:n
        x = (i - 0.5) * W / n - W / 2; z = (j - 0.5) * W / n - W / 2
        r = hypot(x, z)
        r <= R || continue
        vpM[i, j] = planetValue(zones, r, :P); vsM[i, j] = max(0.0, planetValue(zones, r, :S))
        val = wave == :P ? vpM[i, j] : vsM[i, j]
        v[i, j] = val > 0 ? val : NaN            # liquid core has no S waves: masked
    end
    vals = filter(isfinite, v)
    src = (W / 2, margin + 0.1R)                 # 10 % of the radius deep under the "north pole"
    recs = [(W / 2 + 0.98R * sind(θ), W / 2 - 0.98R * cosd(θ)) for θ in 30:30:180]
    label = PLANETFILES[planet][3]
    name = planet == :earth ? (wave == :P ? "Earth (PREM) - P waves" : "Earth (PREM) - S waves (no S in the liquid core!)") : label
    PGModel(name, v, W, W, (floor(minimum(vals)), ceil(maximum(vals))), src, recs, :walls, vpM, vsM)
end
premDisk(dir, wave::Symbol) = planetDisk(dir, :earth, wave)

# ------------------------------------------------------------------ volcano
"Hard rock (4.5 km/s), a liquid magma chamber and conduit (2.5 km/s, no S waves), air above (free surface)."
function volcanoModel()
    W = 10.0; D = 6.0; nx = 400; nz = 240
    v = fill(NaN, nx, nz); vs = fill(NaN, nx, nz)
    ground(x) = x < 2.5 || x > 7.5 ? 2.5 : x < 4.4 ? 2.5 - (x - 2.5) : x > 5.6 ? 0.6 + (x - 5.6) : 0.6
    for j in 1:nz, i in 1:nx
        x = (i - 0.5) * W / nx; z = (j - 0.5) * D / nz
        z < ground(x) && continue                                    # air: outside the medium
        magma = ((x - 5) / 1.3)^2 + ((z - 3.6) / 0.6)^2 < 1 || (abs(x - 5) < 0.14 && z < 3.1)
        v[i, j] = magma ? 2.5 : 4.5; vs[i, j] = magma ? 0.0 : 4.5 / sqrt(3)
    end
    PGModel("Volcano: rock, magma, air above", v, W, D, (2.0, 5.0), (1.5, 3.2),
            [(5.0, 0.75), (3.5, 1.65), (6.5, 1.65), (8.8, 2.6)], :open, copy(v), vs)
end

# ------------------------------------------------------------------ pictures
"Luminance in [0, 1] (0 = black); transparent pixels count as white paper."
function lum(c)
    alpha(c) < 0.5 && return 1.0
    return Float64(gray(convert(Gray, color(c))))
end

"""
    pictureModel(path; vslow = 1.5, vfast = 4.0, invert = false)

Any image becomes a model: dark = hard rock (fast), white = soft (slow).
"""
function pictureModel(path; vslow = 1.5, vfast = 4.0, invert = false, maxpix = 800)
    img = load(path)
    st = max(1, cld(max(size(img)...), maxpix))
    img = img[1:st:end, 1:st:end]
    L = permutedims(lum.(img))                                # (nx, nz)
    invert && (L = 1 .- L)
    v = vfast .- L .* (vfast - vslow)
    W = 10.0; D = W * size(v, 2) / size(v, 1)
    name = "Picture: " * splitext(basename(path))[1]
    PGModel(name, v, W, D, (vslow, vfast), (0.15W, 0.5D), [(0.85W, z) for z in (0.3D, 0.5D, 0.7D)], :open)
end

const PICTURE_EXT = (".png", ".jpg", ".jpeg", ".bmp", ".tif", ".tiff", ".gif")

listPictures(dir) = isdir(dir) ?
    sort([joinpath(dir, f) for f in readdir(dir) if lowercase(splitext(f)[2]) in PICTURE_EXT]) : String[]

"""
    modelLibrary(appDir) -> Vector{Pair{String,Function}}

Labels shown in the menu => functions building the model (loaded only when chosen).
"""
function modelLibrary(appDir)
    lib = Pair{String,Function}[
        "Empty box (same rock everywhere)" => homogeneous,
        "Two layers (soft on top of hard)" => twoLayers,
        "Slow lens (waves get focused)" => lens,
        "Marmousi (oil exploration model)" => () -> marmousi(appDir),
    ]
    push!(lib, "Volcano: rock, magma, air above" => volcanoModel)
    if isfile(planetPath(appDir, :earth))
        push!(lib, "Earth (PREM) - P waves" => () -> planetDisk(appDir, :earth, :P))
        push!(lib, "Earth (PREM) - S waves" => () -> planetDisk(appDir, :earth, :S))
    end
    isfile(planetPath(appDir, :moon)) && push!(lib, "Moon (VPREMOON)" => () -> planetDisk(appDir, :moon, :P))
    isfile(planetPath(appDir, :mars)) && push!(lib, "Mars (TAYAK)" => () -> planetDisk(appDir, :mars, :P))
    for p in listPictures(joinpath(appDir, "pictures"))
        push!(lib, "Picture: " * splitext(basename(p))[1] => () -> pictureModel(p))
    end
    return lib
end

end # module
