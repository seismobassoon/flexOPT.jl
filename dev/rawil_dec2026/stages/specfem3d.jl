# dev/rawil_dec2026/stages/specfem3d.jl -- SPECFEM3D_Cartesian on EXACTLY the medium flexOPT sees
#
# Arbiter between flexOPT and SeismicWavePC: the same model as step2 (the export's values on
# its grid nodes, columns extended above the export's top solid node: vpOp, vsOp, rhoOp of
# step1_model.jl), read by SPECFEM3D as a tomography file (trilinear between nodes), the same
# true topography (bridge/topography.jl) as the top interface of the mesh, the same moment
# tensor and moment function Mt(t) = ∫ stf, the same stations on the surface. Elastic (no Q),
# as flexOPT.
#
# Mesh (xmeshfem3D): one layer between a flat bottom and the topography, NGLL = 5, elements
# of SF_ELEMENT (default 2 km: λs at 0.3 Hz in the slowest rock ≈ 9 km, ≥ 4 elements per S
# wavelength in the compared band 0.1-0.2 Hz). The domain is the exported box plus a margin
# (edge values) on the four sides and below, with Stacey conditions outside the margin, so
# the boundaries are farther than in either solver. MPI: NPROC_XI × NPROC_ETA ranks.
#
# Based on dev/cutCells/specfem3DCases.jl (validated set-up: Par_file keys, external STF
# sampled at (it-1) DT, internal mesher) and EXAMPLES/real_world/Birch_glacier_collapse
# (tomography material "-1 tomography elastic tomography_model.xyz 0 2").
# ENV: SPECFEM3D_ROOT (default ../othersPackages/specfem3d), MPIRUN (default
# /opt/homebrew/bin/mpirun), RAWIL_SF_ELEMENT (km, default 2), RAWIL_SF_MARGIN (km, 20),
# RAWIL_SF_NPROC ("4,2"), RAWIL_SF_DT (s, 0.01).

specfemRoot = get(ENV, "SPECFEM3D_ROOT", normpath(joinpath(flexopt_root, "..", "othersPackages", "specfem3d")))
mpirun = get(ENV, "MPIRUN", "/opt/homebrew/bin/mpirun")
sfElement = parse(Float64, get(ENV, "RAWIL_SF_ELEMENT", "2")) * 1e3
sfMargin = parse(Float64, get(ENV, "RAWIL_SF_MARGIN", "20")) * 1e3
sfNproc = Tuple(parse.(Int, split(get(ENV, "RAWIL_SF_NPROC", "4,2"), ",")))
sfDt = parse(Float64, get(ENV, "RAWIL_SF_DT", "0.01"))
sfLabel = @sprintf("%s_el%.1fkm_m%.0fkm", rawilCase, sfElement / 1e3, sfMargin / 1e3)
sfDir = joinpath(flexopt_root, "data", "specfem3d_benchmarks", "rawil_$(sfLabel)")
sfNet = "CH"

"Set `KEY = value` lines of a SPECFEM parameter file (keys must exist)."
function sfSetParameters!(text::String, values::Dict{String,String})
    for (key, value) in values
        pattern = Regex("(?m)^" * key * "\\s*=.*\$")
        occursin(pattern, text) || error("parameter $key not found in the SPECFEM3D Par_file template")
        text = replace(text, pattern => rpad(key, 32) * "= " * value)
    end
    text
end
sfd(x) = @sprintf("%.6fd0", x)

function sfPrepare()
    isfile(joinpath(specfemRoot, "bin", "xspecfem3D")) || error("SPECFEM3D not built in $specfemRoot (set SPECFEM3D_ROOT)")
    # domain (local metres, origin at the export's first node), NEX multiple of NPROC
    nex = sfNproc[1] * ceil(Int, (xBox[end] - xBox[1] + 2sfMargin) / sfElement / sfNproc[1])
    ney = sfNproc[2] * ceil(Int, (yBox[end] - yBox[1] + 2sfMargin) / sfElement / sfNproc[2])
    xmin = (xBox[1] + xBox[end]) / 2 - nex * sfElement / 2
    ymin = (yBox[1] + yBox[end]) / 2 - ney * sfElement / 2
    xmax, ymax = xmin + nex * sfElement, ymin + ney * sfElement
    zbottom = zBox[1] - sfMargin
    hLocal(x, y) = surfaceAt(xKm[1] + x / 1e3, yKm[1] + y / 1e3) * 1e3        # m, held outside the topography grid
    # top interface: true topography every 250 m
    hstep = 250.0
    nxi = round(Int, (xmax - xmin) / hstep) + 1
    neta = round(Int, (ymax - ymin) / hstep) + 1
    hmax = maximum(hLocal(xmin + i * hstep, ymin + j * hstep) for i in 0:nxi-1, j in 0:neta-1)
    nz = ceil(Int, (hmax - zbottom) / sfElement)
    nstep = ceil(Int, duration / sfDt)

    data = joinpath(sfDir, "DATA"); mesh = joinpath(data, "meshfem3D_files"); tomo = joinpath(data, "tomo_files")
    for d in (mesh, tomo, joinpath(sfDir, "OUTPUT_FILES"), joinpath(sfDir, "DATABASES_MPI"))
        mkpath(d)
    end
    open(joinpath(mesh, "interface_top.dat"), "w") do io
        for j in 0:neta-1, i in 0:nxi-1                # x fastest (meshfem3D reads ix inside iy)
            @printf(io, "%.3f\n", hLocal(xmin + i * hstep, ymin + j * hstep))
        end
    end
    open(joinpath(mesh, "interfaces.dat"), "w") do io
        println(io, "# number of interfaces\n 1")
        println(io, "# SUPPRESS_UTM_PROJECTION NXI NETA LONG_MIN LAT_MIN SPACING_XI SPACING_ETA")
        @printf(io, " .true. %d %d %s %s %s %s\n", nxi, neta, sfd(xmin), sfd(ymin), sfd(hstep), sfd(hstep))
        println(io, " interface_top.dat")
        println(io, "# number of spectral elements in the vertical direction, layer 1")
        println(io, " ", nz)
    end
    write(joinpath(mesh, "Mesh_Par_file"), """
    LATITUDE_MIN                    = $(sfd(ymin))
    LATITUDE_MAX                    = $(sfd(ymax))
    LONGITUDE_MIN                   = $(sfd(xmin))
    LONGITUDE_MAX                   = $(sfd(xmax))
    DEPTH_BLOCK_KM                  = $(sfd(-zbottom / 1e3))
    UTM_PROJECTION_ZONE             = 32
    SUPPRESS_UTM_PROJECTION         = .true.
    INTERFACES_FILE                 = interfaces.dat
    CAVITY_FILE                     = no_cavity.dat
    NEX_XI                          = $nex
    NEX_ETA                         = $ney
    NPROC_XI                        = $(sfNproc[1])
    NPROC_ETA                       = $(sfNproc[2])
    USE_REGULAR_MESH                = .true.
    NDOUBLINGS                      = 0
    NZ_DOUBLING_1                   = 0
    NZ_DOUBLING_2                   = 0
    CREATE_ABAQUS_FILES             = .false.
    CREATE_DX_FILES                 = .false.
    CREATE_VTK_FILES                = .false.
    SAVE_MESH_AS_CUBIT              = .false.
    LOCAL_PATH                      = ./DATABASES_MPI
    THICKNESS_OF_X_PML              = 0.d0
    THICKNESS_OF_Y_PML              = 0.d0
    THICKNESS_OF_Z_PML              = 0.d0
    NMATERIALS                      = 1
    -1 tomography elastic tomography_model.xyz 0 2
    NREGIONS                        = 1
    1  $nex  1  $ney  1  $nz  -1
    """)

    # tomography: flexOPT's nodal model (vpOp, vsOp, rhoOp), extended by edge values over the margin
    tx = collect(xBox[1] - ceil(Int, (xBox[1] - xmin) / dx) * dx : dx : xmax + dx)
    ty = collect(yBox[1] - ceil(Int, (yBox[1] - ymin) / dx) * dx : dx : ymax + dx)
    tz = collect(zBox[1] - ceil(Int, (zBox[1] - zbottom) / dx) * dx : dx : zBox[end])
    idx(v, v0, n) = clamp(round(Int, (v - v0) / dx) + 1, 1, n)
    vpT = [vpOp[idx(x, xBox[1], Nx), idx(y, yBox[1], Ny), idx(z, zBox[1], Nz)] * 1e3 for x in tx, y in ty, z in tz]
    vsT = [vsOp[idx(x, xBox[1], Nx), idx(y, yBox[1], Ny), idx(z, zBox[1], Nz)] * 1e3 for x in tx, y in ty, z in tz]
    rhoT = [rhoOp[idx(x, xBox[1], Nx), idx(y, yBox[1], Ny), idx(z, zBox[1], Nz)] for x in tx, y in ty, z in tz]
    open(joinpath(tomo, "tomography_model.xyz"), "w") do io
        @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", tx[1], ty[1], tz[1], tx[end], ty[end], tz[end])
        @printf(io, "%.3f %.3f %.3f\n", dx, dx, dx)
        @printf(io, "%d %d %d\n", length(tx), length(ty), length(tz))
        @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", extrema(vpT)..., extrema(vsT)..., extrema(rhoT)...)
        for (k, z) in enumerate(tz), (j, y) in enumerate(ty), (i, x) in enumerate(tx)   # x fastest, then y, then z
            @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", x, y, z, vpT[i, j, k], vsT[i, j, k], rhoT[i, j, k])
        end
    end

    par = read(joinpath(specfemRoot, "DATA", "Par_file"), String)
    par = sfSetParameters!(par, Dict(
        "SUPPRESS_UTM_PROJECTION" => ".true.", "NPROC" => string(prod(sfNproc)), "NSTEP" => string(nstep),
        "DT" => @sprintf("%.6f", sfDt), "MODEL" => "default", "TOPOGRAPHY" => ".false.",
        "TOMOGRAPHY_PATH" => "./DATA/tomo_files/",
        "ATTENUATION" => ".false.", "PML_CONDITIONS" => ".false.", "STACEY_ABSORBING_CONDITIONS" => ".true.",
        "STACEY_INSTEAD_OF_FREE_SURFACE" => ".false.", "USE_SOURCES_RECEIVERS_Z" => ".false.",
        "USE_FORCE_POINT_SOURCE" => ".false.", "USE_RICKER_TIME_FUNCTION" => ".false.",
        "USE_EXTERNAL_SOURCE_FILE" => ".true.", "SAVE_SEISMOGRAMS_DISPLACEMENT" => ".false.",
        "SAVE_SEISMOGRAMS_VELOCITY" => ".true.", "SAVE_SEISMOGRAMS_ACCELERATION" => ".false.",
        "MOVIE_SURFACE" => ".false.", "MOVIE_VOLUME" => ".false.", "NTSTEP_BETWEEN_OUTPUT_INFO" => "500",
        "LOCAL_PATH" => "./DATABASES_MPI"))
    write(joinpath(data, "Par_file"), par)

    # moment function Mt(t) = ∫ stf (a CMT source in SPECFEM3D takes the Heaviside-like function),
    # sampled at (it - 1) DT, the time SPECFEM3D applies an external STF at (dev/cutCells)
    stfFile = joinpath(data, "stf_moment.txt")
    open(stfFile, "w") do io
        for it in 1:nstep
            @printf(io, "%.10e\n", momentAt((it - 1) * sfDt))
        end
    end
    # CMTSOLUTION (Harvard USE: r = up, t = south, p = east) from (x east, y north, z up), dyne cm
    dyn = M0 * 1e7
    Mxx, Myy, Mzz, Myz, Mxz, Mxy = mt
    depthKm = (hLocal(xs, ys) - zs) / 1e3                 # USE_SOURCES_RECEIVERS_Z = false: depth below the surface
    open(joinpath(data, "CMTSOLUTION"), "w") do io
        println(io, "PDE 2026 01 01 00 00 00.00 0.0 0.0 $(round(depthKm; digits=3)) 5.8 5.8 RAWIL")
        println(io, "event name:       RAWIL")
        println(io, "time shift:       0.0000")
        println(io, "half duration:    0.0000")
        @printf(io, "latorUTM:         %.4f\n", ys)
        @printf(io, "longorUTM:        %.4f\n", xs)
        @printf(io, "depth:            %.6f\n", depthKm)
        @printf(io, "Mrr:     %.6e\n", dyn * Mzz)
        @printf(io, "Mtt:     %.6e\n", dyn * Myy)
        @printf(io, "Mpp:     %.6e\n", dyn * Mxx)
        @printf(io, "Mrt:     %.6e\n", -dyn * Myz)
        @printf(io, "Mrp:     %.6e\n", dyn * Mxz)
        @printf(io, "Mtp:     %.6e\n", -dyn * Mxy)
        println(io, stfFile)
    end
    open(joinpath(data, "STATIONS"), "w") do io
        for s in 1:nStations        # STA NET lat(y) lon(x) elevation burial (on the surface)
            @printf(io, "%s %s %.4f %.4f 0.0 0.0\n", stationNames[s], sfNet,
                (stationN[s] - yKm[1]) * 1e3, (stationE[s] - xKm[1]) * 1e3)
        end
    end
    @printf("SPECFEM3D %s: %d × %d × %d elements of %.1f km (NGLL 5), domain %.0f × %.0f km, bottom %.0f km, margin %.0f km, DT %.4f s, %d steps, %d ranks\n",
        sfLabel, nex, ney, nz, sfElement / 1e3, (xmax - xmin) / 1e3, (ymax - ymin) / 1e3, zbottom / 1e3,
        sfMargin / 1e3, sfDt, nstep, prod(sfNproc))
    @printf("  source depth below the surface %.3f km; tomography %d × %d × %d nodes\n", depthKm, length(tx), length(ty), length(tz))
    return nstep
end

sfSolverLog = joinpath(sfDir, "OUTPUT_FILES", "output_solver.txt")
sfDone() = isfile(sfSolverLog) && occursin("End of the simulation", read(sfSolverLog, String))
("specfem" in DEV.redo || "all" in DEV.redo) && isdir(sfDir) && (rm(sfDir; recursive=true); println("--redo=specfem: removed ", sfDir))
if !sfDone()
    sfPrepare()
    np = prod(sfNproc)
    tRun = @elapsed for exe in ("xmeshfem3D", "xgenerate_databases", "xspecfem3D")
        println("  running ", exe, " on ", np, " ranks ..."); flush(stdout)
        t = @elapsed cd(sfDir) do
            run(pipeline(`$mpirun -np $np $(joinpath(specfemRoot, "bin", exe))`;
                stdout=joinpath(sfDir, "OUTPUT_FILES", "$(exe).log"), stderr=joinpath(sfDir, "OUTPUT_FILES", "$(exe).err")))
        end
        @printf("  %s: %.0f s\n", exe, t)
    end
    sfDone() || error("SPECFEM3D did not finish: see $(joinpath(sfDir, "OUTPUT_FILES"))")
    @printf("SPECFEM3D done in %.0f s\n", tRun)
else
    println("SPECFEM3D: existing run reused ($sfDir)")
end

# ---- velocity seismograms -> traces (time, component x|y|z, station) every OUTPUT_DT
sfOut = joinpath(sfDir, "OUTPUT_FILES")
function sfTrace(name, comps)
    for comp in comps
        hits = filter(f -> occursin(Regex("^$(sfNet)\\.$(name)\\..X$(comp)\\.semv\$"), f), readdir(sfOut))
        length(hits) == 1 || continue
        a = [parse.(Float64, split(l)) for l in eachline(joinpath(sfOut, only(hits))) if !isempty(strip(l))]
        return first.(a), last.(a)
    end
    error("seismogram $(sfNet).$(name).?X[$(join(comps))].semv not found in $sfOut")
end
sfTimes = collect(0:OUTPUT_DT:duration + 1e-9)
sfVel = zeros(length(sfTimes), 3, nStations)
for s in 1:nStations, (c, comps) in enumerate((("X", "E"), ("Y", "N"), ("Z",)))
    t, v = sfTrace(stationNames[s], comps)
    sfVel[:, c, s] .= [begin
        k = clamp(searchsortedlast(t, τ), 1, length(t) - 1)
        w = clamp((τ - t[k]) / (t[k+1] - t[k]), 0, 1)
        (1 - w) * v[k] + w * v[k+1]
    end for τ in sfTimes]
end
sfTracesDir = joinpath(DEV_OUTPUT_DIR[], "specfem3d_$(sfLabel)", "traces")
mkpath(sfTracesDir)
write(joinpath(sfTracesDir, "time.f64"), sfTimes)
write(joinpath(sfTracesDir, "velocity.f64"), sfVel)
open(io -> foreach(n -> println(io, n), stationNames), joinpath(sfTracesDir, "names.txt"), "w")
open(io -> println(io, join(size(sfVel), " ")), joinpath(sfTracesDir, "shape.txt"), "w")
cp(joinpath(sfOut, "output_solver.txt"), joinpath(dirname(sfTracesDir), "output_solver.txt"); force=true)
println("SPECFEM3D traces -> ", sfTracesDir, "  (peak |v| = ", @sprintf("%.3e", maximum(abs, sfVel)), " m/s)")
