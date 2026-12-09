# dev/rawil_dec2026/stages/step1_model.jl
# Read the raw export (bridge/toFlexOPT.jl), check the grid and the column
# structure, place the source and the stations. Cheap: not cached.

# ---------------------------------------------------------------- grid and model
Nx, Ny, Nz = parse.(Int, split(readline(joinpath(rawDir, "shape.txt"))))
readRaw(name, T, dims...) = read!(joinpath(rawDir, name), zeros(T, dims...))
xKm, yKm, zKm = readRaw("x.f64", Float64, Nx), readRaw("y.f64", Float64, Ny), readRaw("z.f64", Float64, Nz)
vpKm = Float64.(readRaw("vp.f32", Float32, Nx, Ny, Nz))     # km/s
vsKm = Float64.(readRaw("vs.f32", Float32, Nx, Ny, Nz))     # km/s
rhoSI = Float64.(readRaw("rho.f32", Float32, Nx, Ny, Nz))   # kg/m³
qpModel = readRaw("qp.f32", Float32, Nx, Ny, Nz)
qsModel = readRaw("qs.f32", Float32, Nx, Ny, Nz)
phase = readRaw("phase.i8", Int8, Nx, Ny, Nz)

# optional sub-box (ENV RAWIL_SUBBOX = "E0,E1,N0,N1,zbottom", km): a cut-out of the export for the
# costlier variants (OPT5, frequency domain); stations outside it are dropped. SPECFEM3D and
# every flexOPT variant of the same tag (rawilTag) see the same cut-out.
if !isempty(RAWIL_SUBBOX)
    sb = parse.(Float64, split(RAWIL_SUBBOX, ","))
    iK = findall(v -> sb[1] - 1e-6 <= v <= sb[2] + 1e-6, xKm)
    jK = findall(v -> sb[3] - 1e-6 <= v <= sb[4] + 1e-6, yKm)
    kK = findall(v -> v >= sb[5] - 1e-6, zKm)
    global xKm = xKm[iK]; global yKm = yKm[jK]; global zKm = zKm[kK]
    global vpKm = vpKm[iK, jK, kK]; global vsKm = vsKm[iK, jK, kK]; global rhoSI = rhoSI[iK, jK, kK]
    global qpModel = qpModel[iK, jK, kK]; global qsModel = qsModel[iK, jK, kK]; global phase = phase[iK, jK, kK]
    global Nx = length(iK); global Ny = length(jK); global Nz = length(kK)
    @printf("sub-box %s: E %.1f-%.1f, N %.1f-%.1f, z ≥ %.1f km -> %d × %d × %d points\n", rawilTag,
        xKm[1], xKm[end], yKm[1], yKm[end], zKm[1], Nx, Ny, Nz)
end

spacing(v) = (s = diff(v); (minimum(s), maximum(s)))
dxKm = spacing(xKm)[1]
for (name, v) in (("x", xKm), ("y", yKm), ("z", zKm))
    lo, hi = spacing(v)
    isapprox(lo, hi; rtol=1e-6) && isapprox(lo, dxKm; rtol=1e-6) ||
        error("$name spacing $(lo)-$(hi) km: OPT3 here needs one uniform spacing dx = dy = dz (export with <dx> = <dz>)")
end
isapprox(dxKm, EXPECTED_SPACING_KM[rawilCase]; rtol=1e-6) ||
    @warn "case $rawilCase expects dx = $(EXPECTED_SPACING_KM[rawilCase]) km, the raw input has $dxKm km"
dx = dxKm * 1e3                                       # m
xBox, yBox, zBox = (xKm .- xKm[1]) .* 1e3, (yKm .- yKm[1]) .* 1e3, zKm .* 1e3   # m, box origin at the SW corner

# ---------------------------------------------------------------- true topography (bridge/topography.jl)
isfile(joinpath(rawDir, "topo.f64")) || error("""no topography in $rawDir: run, in ValaisRawilWaves,
  RAWIL_CONFIG=gh200_1hz_full_v2 julia +1.13 --project=. ../flexOPT/dev/rawil_dec2026/bridge/topography.jl $rawDir""")
ntx, nty = parse.(Int, split(readline(joinpath(rawDir, "topo_shape.txt"))))
topoX = read!(joinpath(rawDir, "topo_x.f64"), zeros(ntx))
topoY = read!(joinpath(rawDir, "topo_y.f64"), zeros(nty))
topoKm = read!(joinpath(rawDir, "topo.f64"), zeros(ntx, nty))
"Surface elevation (km) at (E, N) in km: bilinear, held at the edges of the topography grid."
function surfaceAt(E, N)
    fx = clamp((E - topoX[1]) / (topoX[2] - topoX[1]) + 1, 1, ntx - 1e-9)
    fy = clamp((N - topoY[1]) / (topoY[2] - topoY[1]) + 1, 1, nty - 1e-9)
    i, j = floor(Int, fx), floor(Int, fy)
    a, b = fx - i, fy - j
    (1 - a) * (1 - b) * topoKm[i, j] + a * (1 - b) * topoKm[i+1, j] + (1 - a) * b * topoKm[i, j+1] + a * b * topoKm[i+1, j+1]
end
maxTopoKm = maximum(topoKm)
@printf("topography: %d × %d, dx = %.3f km, elevation %.3f-%.3f km\n", ntx, nty, topoX[2] - topoX[1], extrema(topoKm)...)

# The export stops at the region's top (4 km at dz = 2 km), where the highest peaks
# can still be solid. The free surface needs air above every column: add air layers
# (phase 0, vp = vs = 0, rho = 1, as the export's own air) until the top layer is all air.
nAirAdded = 0
while any(@view(phase[:, :, end]) .!= 0) || zKm[end] < maxTopoKm + VOID_CAP_CELLS * dxKm
    global phase = cat(phase, zeros(Int8, Nx, Ny, 1); dims=3)
    global vpKm = cat(vpKm, zeros(Nx, Ny, 1); dims=3)
    global vsKm = cat(vsKm, zeros(Nx, Ny, 1); dims=3)
    global rhoSI = cat(rhoSI, ones(Nx, Ny, 1); dims=3)
    global qpModel = cat(qpModel, zeros(Float32, Nx, Ny, 1); dims=3)
    global qsModel = cat(qsModel, zeros(Float32, Nx, Ny, 1); dims=3)
    global zKm = vcat(zKm, zKm[end] + dxKm)
    global zBox = zKm .* 1e3
    global Nz += 1
    global nAirAdded += 1
end
nAirAdded > 0 && @printf("added %d air layer(s) on top (z up to %.2f km): the cut-cell surface needs %d void layers above the highest topography\n", nAirAdded, zKm[end], VOID_CAP_CELLS)
solidMask = phase .!= 0                               # phase 0 = air (vp = vs = 0, rho = 1)
materialFS = solidMask
@assert all(@view solidMask[:, :, 1]) "the bottom layer must be all solid"
@assert all(.!@view solidMask[:, :, end])
@assert all(vsKm[solidMask] .> 0) "solid cells with vs = 0"
topRock = zeros(Int, Nx, Ny)
for j in 1:Ny, i in 1:Nx
    k = findlast(@view solidMask[i, j, :])
    topRock[i, j] = k
    all(@view solidMask[i, j, 1:k]) || @warn "column ($i, $j) is not solid then air from the bottom up" maxlog = 5
end
surfaceElevationKm = [zKm[topRock[i, j]] for i in 1:Nx, j in 1:Ny]      # export staircase (figure only)

# Material for the operators: the free surface is the level set of the true topography, not
# the export's phases, so every node gets solid properties; nodes above the export's top solid
# node take the values of that node (column extended upwards). The void is decided by φ.
vpOp, vsOp, rhoOp = copy(vpKm), copy(vsKm), copy(rhoSI)
for j in 1:Ny, i in 1:Nx
    k = topRock[i, j]
    vpOp[i, j, k+1:end] .= vpKm[i, j, k]
    vsOp[i, j, k+1:end] .= vsKm[i, j, k]
    rhoOp[i, j, k+1:end] .= rhoSI[i, j, k]
end
surfaceTrueKm = [surfaceAt(xKm[i], yKm[j]) for i in 1:Nx, j in 1:Ny]
@printf("true surface on the grid columns: %.2f-%.2f km (export staircase %.2f-%.2f km)\n",
    extrema(surfaceTrueKm)..., extrema(surfaceElevationKm)...)
vpMaximum = maximum(vpKm[solidMask])                  # km/s
@assert minimum(vpKm[solidMask] .^ 2 .- (4 / 3) .* vsKm[solidMask] .^ 2) > 0 "negative bulk modulus"
modelHash = string(hash((xKm, yKm, zKm, vpKm, vsKm, rhoSI, phase)); base=16)

@printf("model: %d × %d × %d = %.2f M points, dx = dy = dz = %.3f km, %.1f %% air\n",
    Nx, Ny, Nz, Nx * Ny * Nz / 1e6, dxKm, 100count(.!solidMask) / length(solidMask))
@printf("       E %.2f-%.2f, N %.2f-%.2f, z %.2f-%.2f km; rock top %.2f-%.2f km\n",
    extrema(xKm)..., extrema(yKm)..., extrema(zKm)..., extrema(surfaceElevationKm)...)
@printf("       solid: Vp %.2f-%.2f, Vs %.2f-%.2f km/s, ρ %.0f-%.0f kg/m³, Qs %.0f-%.0f (not used: elastic)\n",
    extrema(vpKm[solidMask])..., extrema(vsKm[solidMask])..., extrema(rhoSI[solidMask])..., extrema(qsModel[solidMask])...)
vsLow = sort(vsKm[solidMask])
@printf("       Vs percentiles 0.1 / 1 / 50 %%: %.2f / %.2f / %.2f km/s; OPT3 (4 points per λs) resolves %.2f Hz at the 1 %% Vs\n",
    vsLow[max(1, round(Int, 0.001length(vsLow)))], vsLow[max(1, round(Int, 0.01length(vsLow)))],
    vsLow[round(Int, 0.5length(vsLow))], vsLow[max(1, round(Int, 0.01length(vsLow)))] / (4dxKm))

# ---------------------------------------------------------------- source
srcRow = readdlm(joinpath(rawDir, "source.csv"), ','; header=true)[1]
srcE, srcN, srcZ, M0 = Float64.(srcRow[1, 1:4])
mt = Float64.(srcRow[1, 5:10])                        # Mxx, Myy, Mzz, Myz, Mxz, Mxy (x east, y north, z up)
Mten = [mt[1] mt[6] mt[5]; mt[6] mt[2] mt[4]; mt[5] mt[4] mt[3]]
@assert xKm[1] <= srcE <= xKm[end] && yKm[1] <= srcN <= yKm[end] "source outside the box"
xs = (srcE - xKm[1]) * 1e3; ys = (srcN - yKm[1]) * 1e3; zs = srcZ * 1e3
stfRaw = readdlm(joinpath(rawDir, "stf.csv"), ','; header=true)[1]
stfT, stfV = Float64.(stfRaw[:, 1]), Float64.(stfRaw[:, 2])
momentFraction = zeros(length(stfT))                  # Mt(t) = ∫0^t stf (trapezoid)
for k in 2:length(stfT)
    momentFraction[k] = momentFraction[k-1] + 0.5 * (stfV[k] + stfV[k-1]) * (stfT[k] - stfT[k-1])
end
"Fraction of the moment released at t (0 before the origin, last value after 20 s)."
function momentAt(t)
    t <= stfT[1] && return 0.0
    t >= stfT[end] && return momentFraction[end]
    k = searchsortedlast(stfT, t)
    w = (t - stfT[k]) / (stfT[k+1] - stfT[k])
    return (1 - w) * momentFraction[k] + w * momentFraction[k+1]
end
"Moment rate stf(t) (0 outside the stf samples)."
function rateAt(t)
    (t <= stfT[1] || t >= stfT[end]) && return 0.0
    k = searchsortedlast(stfT, t)
    w = (t - stfT[k]) / (stfT[k+1] - stfT[k])
    return (1 - w) * stfV[k] + w * stfV[k+1]
end
sourceTimeAt(t) = SOURCE_KIND == "rate" ? rateAt(t) : momentAt(t)
@printf("source: E %.3f N %.3f z %.3f km, M0 = %.3e N m, ∫stf = %.6f, %d stf samples\n",
    srcE, srcN, srcZ, M0, momentFraction[end], length(stfT))

# ---------------------------------------------------------------- stations
staRaw = readdlm(joinpath(rawDir, "stations.csv"), ','; header=true)[1]
stationNames = String.(strip.(string.(staRaw[:, 1])))
stationE, stationN = Float64.(staRaw[:, 2]), Float64.(staRaw[:, 3])
let keep = [xKm[1] <= stationE[s] <= xKm[end] && yKm[1] <= stationN[s] <= yKm[end] for s in eachindex(stationE)]
    count(.!keep) > 0 && println("stations outside the box, dropped: ", join(stationNames[.!keep], ", "))
    global stationNames = stationNames[keep]; global stationE = stationE[keep]; global stationN = stationN[keep]
end
nStations = length(stationNames)
"Bilinear weights of (E, N) on the column grid: 4 (i, j, w)."
function columnWeights(E, N)
    fi = clamp((E - xKm[1]) / dxKm + 1, 1, Nx - 1e-9); fj = clamp((N - yKm[1]) / dxKm + 1, 1, Ny - 1e-9)
    i, j = floor(Int, fi), floor(Int, fj)
    a, b = fi - i, fj - j
    return [(i, j, (1 - a) * (1 - b)), (i + 1, j, a * (1 - b)), (i, j + 1, (1 - a) * b), (i + 1, j + 1, a * b)]
end
stationColumns = [columnWeights(stationE[s], stationN[s]) for s in 1:nStations]
stationElevationKm = [surfaceAt(stationE[s], stationN[s]) for s in 1:nStations]
inside = [xKm[1] <= stationE[s] <= xKm[end] && yKm[1] <= stationN[s] <= yKm[end] for s in 1:nStations]
all(inside) || @warn "stations outside the box: $(stationNames[.!inside])"
@printf("stations: %d, surface elevation %.2f-%.2f km at the stations\n", nStations, extrema(stationElevationKm)...)

# ---------------------------------------------------------------- reference traces (A, B)
function readTraces(dir)
    nt, nc, ns = parse.(Int, split(readline(joinpath(dir, "shape.txt"))))
    t = read!(joinpath(dir, "time.f64"), zeros(nt))
    v = read!(joinpath(dir, "velocity.f64"), zeros(nt, nc, ns))
    names = filter(!isempty, readlines(joinpath(dir, "names.txt")))
    return (t=t, v=v, names=names)
end
references = Dict{String,Any}()
for run in REFERENCE_RUNS
    dir = joinpath(rawDir, "reference", run)
    isdir(dir) ? (references[run] = readTraces(dir)) : @warn "reference $run not found in $dir (rerun bridge/toFlexOPT.jl)"
end

# ---------------------------------------------------------------- size and memory of the OPT run
dtOPT = courant * dx / (sqrt(3) * vpMaximum * 1e3)
optSteps = ceil(Int, duration / dtOPT)
nWholePoints = (Nx + 2cerjanCells) * (Ny + 2cerjanCells) * (Nz + cerjanCells)
memoryGB = nWholePoints * 40e3 / 1e9      # dev/cutCells: ~15 kB/node for A, L, R + copies while rows are installed
@printf("OPT3: dt = %.4f s, %d steps for %.0f s; whole grid %.2f M points (%d Cerjan cells outside), peak memory ≈ %.0f GB (rough; machine %.0f GB)\n",
    dtOPT, optSteps, duration, nWholePoints / 1e6, cerjanCells, memoryGB, Sys.total_memory() / 2^30)
memoryGB > 0.8 * Sys.total_memory() / 1e9 && @warn "the operators may not fit in memory on this machine"
