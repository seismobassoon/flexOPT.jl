# dev/asama_dec2026/stages/specfem.jl -- STEP 5: SPECFEM3D_Cartesian on EXACTLY the same problem
#
# Same medium (the nodal model the waves see, vpW / vsW / rhoW, as a tomography file read
# trilinearly), same surface h(x, y) as the top interface of the mesh, same sheet forces
# (one FORCESOLUTION entry per sheet node and per term of f = M (Fr r + Frd r'), each with its
# own external source time function = the delayed Ricker or its derivative), same receivers
# (USE_SOURCES_RECEIVERS_Z: z in metres). Elastic, Stacey on the 4 sides + bottom, margin
# SPECFEM_MARGIN outside the box (model = edge values there). Set-up of
# dev/cutCells/specfem3DCases.jl (validated: external STF sampled at (it-1) DT, time origin 0)
# and dev/rawil_dec2026/stages/specfem3d.jl (tomography + topography, MPI).
# ENV: SPECFEM3D_ROOT (default ../othersPackages/specfem3d next to flexOPT), MPIRUN
# (default /opt/homebrew/bin/mpirun), ASAMA_SF_ELEMENT (m), ASAMA_SF_NPROC ("4,2"), ASAMA_SF_DT (s).
# One run per plane wave in data/specfem3d_benchmarks/asama_<case>_<wave>_el<element>/.

include(joinpath(ASAMA_STAGES, "planewave_sheet.jl"))
specfemRoot = get(ENV, "SPECFEM3D_ROOT", normpath(joinpath(flexopt_root, "..", "othersPackages", "specfem3d")))
isdir(specfemRoot) || (specfemRoot = normpath(joinpath(flexopt_root, "..", "..", "..", "..", "othersPackages", "specfem3d")))  # from a worktree
mpirun = get(ENV, "MPIRUN", "/opt/homebrew/bin/mpirun")
sfNet = "AS"
sfName(r) = replace(r.name, "N." => "")                     # SPECFEM station names: no dots

function sfSetParameters!(text::String, values::Dict{String,String})
    for (key, value) in values
        pattern = Regex("(?m)^" * key * "\\s*=.*\$")
        occursin(pattern, text) || error("parameter $key not found in the SPECFEM3D Par_file template")
        text = replace(text, pattern => rpad(key, 32) * "= " * value)
    end
    text
end
sfd(x) = @sprintf("%.6fd0", x)

function sfPrepare(dir, pw)
    isfile(joinpath(specfemRoot, "bin", "xspecfem3D")) || error("SPECFEM3D not built in $specfemRoot (set SPECFEM3D_ROOT)")
    el, np = SPECFEM.element, SPECFEM.nproc
    L = BOX_HALF_WIDTH + SPECFEM_MARGIN
    nex = np[1] * ceil(Int, 2L / el / np[1]); ney = np[2] * ceil(Int, 2L / el / np[2])
    xmin, ymin = -nex * el / 2, -ney * el / 2
    xmax, ymax = -xmin, -ymin
    zbottom = zBox[1] - SPECFEM_MARGIN
    hstep = SURFACE_STEP
    nxi, neta = round(Int, (xmax - xmin) / hstep) + 1, round(Int, (ymax - ymin) / hstep) + 1
    hmax = maximum(surfaceAt(xmin + i * hstep, ymin + j * hstep) for i in 0:nxi-1, j in 0:neta-1)
    nz = ceil(Int, (hmax - zbottom) / el)
    nstep = ceil(Int, cfg.duration / SPECFEM.dt)
    data = joinpath(dir, "DATA"); mesh = joinpath(data, "meshfem3D_files"); tomo = joinpath(data, "tomo_files")
    stfDir = joinpath(data, "stf")
    for d in (mesh, tomo, stfDir, joinpath(dir, "OUTPUT_FILES"), joinpath(dir, "DATABASES_MPI"))
        mkpath(d)
    end
    open(joinpath(mesh, "interface_top.dat"), "w") do io
        for j in 0:neta-1, i in 0:nxi-1
            @printf(io, "%.3f\n", surfaceAt(xmin + i * hstep, ymin + j * hstep))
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
    UTM_PROJECTION_ZONE             = 54
    SUPPRESS_UTM_PROJECTION         = .true.
    INTERFACES_FILE                 = interfaces.dat
    CAVITY_FILE                     = no_cavity.dat
    NEX_XI                          = $nex
    NEX_ETA                         = $ney
    NPROC_XI                        = $(np[1])
    NPROC_ETA                       = $(np[2])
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
    # tomography: the nodal model of the waves, edge values over the margin
    tx = collect(xBox[1] - ceil(Int, (xBox[1] - xmin) / dx) * dx : dx : xmax + dx)
    ty = collect(yBox[1] - ceil(Int, (yBox[1] - ymin) / dx) * dx : dx : ymax + dx)
    tz = collect(zBox[1] - ceil(Int, (zBox[1] - zbottom) / dx) * dx : dx : zBox[end])
    idx(v, v0, n) = clamp(round(Int, (v - v0) / dx) + 1, 1, n)
    open(joinpath(tomo, "tomography_model.xyz"), "w") do io
        val(A, x, y, z) = A[idx(x, xBox[1], Nx), idx(y, yBox[1], Ny), idx(z, zBox[1], Nz)]
        vals = [(1e3val(vpW, x, y, z), 1e3val(vsW, x, y, z), 1e3val(rhoW, x, y, z)) for x in tx, y in ty, z in tz]
        @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", tx[1], ty[1], tz[1], tx[end], ty[end], tz[end])
        @printf(io, "%.3f %.3f %.3f\n", dx, dx, dx)
        @printf(io, "%d %d %d\n", length(tx), length(ty), length(tz))
        @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", extrema(first.(vals))..., extrema(getindex.(vals, 2))..., extrema(last.(vals))...)
        for k in eachindex(tz), j in eachindex(ty), i in eachindex(tx)
            @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", tx[i], ty[j], tz[k], vals[i, j, k]...)
        end
    end
    par = read(joinpath(specfemRoot, "DATA", "Par_file"), String)
    par = sfSetParameters!(par, Dict(
        "SUPPRESS_UTM_PROJECTION" => ".true.", "NPROC" => string(prod(np)), "NSTEP" => string(nstep),
        "DT" => @sprintf("%.6f", SPECFEM.dt), "MODEL" => "default", "TOPOGRAPHY" => ".false.",
        "TOMOGRAPHY_PATH" => "./DATA/tomo_files/",
        "ATTENUATION" => ".false.", "PML_CONDITIONS" => ".false.", "STACEY_ABSORBING_CONDITIONS" => ".true.",
        "STACEY_INSTEAD_OF_FREE_SURFACE" => ".false.", "USE_SOURCES_RECEIVERS_Z" => ".true.",
        "USE_FORCE_POINT_SOURCE" => ".true.", "USE_RICKER_TIME_FUNCTION" => ".false.",
        "USE_EXTERNAL_SOURCE_FILE" => ".true.", "SAVE_SEISMOGRAMS_DISPLACEMENT" => ".true.",
        "SAVE_SEISMOGRAMS_VELOCITY" => ".false.", "SAVE_SEISMOGRAMS_ACCELERATION" => ".false.",
        "MOVIE_SURFACE" => ".false.", "MOVIE_VOLUME" => ".false.", "NTSTEP_BETWEEN_OUTPUT_INFO" => "500",
        "LOCAL_PATH" => "./DATABASES_MPI"))
    write(joinpath(data, "Par_file"), par)
    # sources: one entry per node and per non-zero term; one STF file per (term, delay)
    sg = asamaSheet(pw)
    stfFiles = Dict{Tuple{Symbol,Int},String}()
    function stfFile(term, τ)
        key = (term, round(Int, τ * 1e6))
        get!(stfFiles, key) do
            f = joinpath(stfDir, "$(term)_$(length(stfFiles) + 1).txt")
            open(f, "w") do io
                for it in 1:nstep
                    t = (it - 1) * SPECFEM.dt - sg.t0 - τ
                    @printf(io, "%.10e\n", term === :r ? rickerR(t, sg.fPeak) : rickerRd(t, sg.fPeak))
                end
            end
            f
        end
    end
    nForces = 0
    open(joinpath(data, "FORCESOLUTION"), "w") do io
        for (q, I) in enumerate(sg.idx), (term, F) in ((:r, sg.Fr), (:rd, sg.Frd))
            v = F[q, :]
            a = norm(v)
            a > 1e-12 * maximum(abs, sg.Fr) || continue
            nForces += 1
            println(io, "FORCE  ", lpad(nForces, 6, '0'))
            println(io, "time shift:     0.0000")
            println(io, "f0:             $(sg.fPeak)")
            println(io, "latorUTM:       $(yBox[I[2]])")
            println(io, "longorUTM:      $(xBox[I[1]])")
            println(io, "depth:          $(zBox[I[3]])")
            println(io, "source time function:            0")
            println(io, "factor force source:             $(PW_AMPLITUDE * dx^3 * a)")
            println(io, "component dir vect source E:     $(v[1] / a)")
            println(io, "component dir vect source N:     $(v[2] / a)")
            println(io, "component dir vect source Z_UP:  $(v[3] / a)")
            println(io, stfFile(term, sg.Tau[q]))
        end
    end
    open(joinpath(data, "STATIONS"), "w") do io
        for r in receivers
            @printf(io, "%s %s %.4f %.4f 0.0 %.4f\n", sfName(r), sfNet, r.y, r.x, r.z)
        end
    end
    @printf("SPECFEM3D %s: %d × %d × %d elements of %.1f km, domain ±%.0f km, bottom %.1f km, DT %.4f s, %d steps, %d forces, %d STF files, %d ranks\n",
        pw.name, nex, ney, nz, el / 1e3, L / 1e3, zbottom / 1e3, SPECFEM.dt, nstep, nForces, length(stfFiles), prod(np))
end

sfDir(pw) = joinpath(flexopt_root, "data", "specfem3d_benchmarks", @sprintf("asama_%s_%s_el%.0fm", asamaCase, pw.name, SPECFEM.element))
function sfRun(pw)
    dir = sfDir(pw)
    log = joinpath(dir, "OUTPUT_FILES", "output_solver.txt")
    done() = isfile(log) && occursin("End of the simulation", read(log, String))
    ("specfem" in DEV.redo || "all" in DEV.redo) && isdir(dir) && rm(dir; recursive=true)
    if !done()
        DEV.steps == ["compare"] && error("no SPECFEM3D run for $(pw.name) yet: run the `specfem` step first")
        sfPrepare(dir, pw)
        n = prod(SPECFEM.nproc)
        t = @elapsed for exe in ("xmeshfem3D", "xgenerate_databases", "xspecfem3D")
            println("  running ", exe, " on ", n, " ranks ..."); flush(stdout)
            cd(dir) do
                run(pipeline(`$mpirun -np $n $(joinpath(specfemRoot, "bin", exe))`;
                    stdout=joinpath(dir, "OUTPUT_FILES", "$(exe).log"), stderr=joinpath(dir, "OUTPUT_FILES", "$(exe).err")))
            end
        end
        done() || error("SPECFEM3D did not finish: see $(joinpath(dir, "OUTPUT_FILES"))")
        @printf("SPECFEM3D %s done in %.0f s\n", pw.name, t)
    else
        println("SPECFEM3D ", pw.name, ": existing run reused (", dir, ")")
    end
    # displacement at the receivers, box components (x, y, z) = SPECFEM (X, Y, Z)
    out = joinpath(dir, "OUTPUT_FILES")
    files = readdir(out)
    function trace(name, comp)
        hits = filter(f -> occursin(Regex("^$(sfNet)\\.$(name)\\..X$(comp)\\.semd\$"), f), files)
        length(hits) == 1 || error("seismogram $(sfNet).$(name).?X$(comp).semd not found in $out")
        a = [parse.(Float64, split(l)) for l in eachline(joinpath(out, only(hits))) if !isempty(strip(l))]
        first.(a), last.(a)
    end
    t = trace(sfName(receivers[1]), "X")[1]
    U = zeros(length(t), 3, nReceivers)
    for (k, r) in enumerate(receivers), (c, comp) in enumerate(("X", "Y", "Z"))
        U[:, c, k] .= trace(sfName(r), comp)[2]
    end
    return (times=t, U=U)
end

specfemResults = Dict{String,Any}()
for pw in PLANE_WAVES
    specfemResults[pw.name] = sfRun(pw)
    @printf("SPECFEM3D %s: %d samples, peak |u| %.3e m\n", pw.name, length(specfemResults[pw.name].times),
        maximum(abs, specfemResults[pw.name].U))
end
