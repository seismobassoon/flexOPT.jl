# helpers/specfem3DVolume.jl -- SPECFEM3D_Cartesian on a gridded model with a real relief (Claude-authored, January 2027)
#
# One point force in a model given on the nodes of a regular grid (read by SPECFEM3D as a tomography file, trilinear between the
# nodes), under the free surface z = height(x, y): the same medium, force and receivers as flexOPT. Set-up taken from
# dev/cutCells/specfem3DCases.jl and dev/rawil_dec2026/stages/specfem3d.jl (internal mesher, external source time function
# sampled at (it - 1) DT, Stacey edges, z of source and receivers in metres). `src/` is not modified.
#
# ENV: SPECFEM3D_ROOT (default ../othersPackages/specfem3d next to flexOPT), SPECFEM3D_MPIRUN (default /opt/homebrew/bin/mpirun
# when it exists, else mpirun), SPECFEM3D_NPROC ("2,2": partition of the mesher).

using Printf
# needs helpers/ghostFreeSurface.jl (_hermiteWeights)

_sf3(x) = @sprintf("%.6fd0", x)
function _sf3Parameters(text, values)
    for (key, value) in values
        pattern = Regex("(?m)^" * key * "\\s*=.*\$")
        occursin(pattern, text) || error("parameter $key not found in the SPECFEM3D Par_file")
        text = replace(text, pattern => rpad(key, 32) * "= " * value)
    end
    text
end
"Model sampled `n` times finer with the cubic interpolation of `surfaceHeight`: SPECFEM3D is linear between the nodes of its file, OPT5 is not."
function _sf3Refine(a, axes, n)
    n == 1 && return a
    for d in 1:3
        fine = [_hermiteWeights(1 + (k - 1) / n, size(a, d)) for k in 1:(size(a, d) - 1) * n + 1]
        a = cat((sum(c * selectdim(a, d, i:i) for (i, c) in w) for w in fine)...; dims=d)
    end
    a
end

"""
    specfem3DForce(directory, root, (x, y, z), (rho, vp, vs), height; source, force, signal, receivers, duration,
        element, margin, refine=1, run=true) -> (times, u)

Displacement `u[time, component, receiver]` (m; x, y, z up) of the vertical force `force` (N) times `signal(t)` at `source`.
Axes in metres (z up), materials in SI **without void values** (continue the rock above the ground first).
`element`: size of the elements (m), 5 points each. `margin`: rock added on the four sides and below (edge values,
which SPECFEM3D itself continues outside the file). `refine`: nodes of the model file per node of the model, along each axis.
A finished run in `directory` is read again only if its parameters are the same.
"""
function specfem3DForce(directory, root, axes, model, height; source, force, signal, receivers, duration, element, margin, refine::Int=1,
        nproc=Tuple(parse.(Int, split(get(ENV, "SPECFEM3D_NPROC", "2,2"), ","))), run=true)
    x, y, z = axes; rho, vp, vs = model
    all(size(m) == map(length, axes) for m in model) || throw(DimensionMismatch("model and axes differ"))
    minimum(vs) > 0 || throw(ArgumentError("void values in the model: continue the rock first"))
    span(a, n) = n * cld(a[end] - a[1] + 2margin, element * n)
    h = x[2] - x[1]; nex, ney = Int(span(x, nproc[1])), Int(span(y, nproc[2]))
    xmin, ymin = (x[1] + x[end] - nex * element) / 2, (y[1] + y[end] - ney * element) / 2
    xmax, ymax, zmin = xmin + nex * element, ymin + ney * element, z[1] - margin
    top = [height(xmin + i * element, ymin + j * element) for i in 0:nex, j in 0:ney]
    nz = ceil(Int, (maximum(top) - zmin) / element)
    dt = 0.3 * 0.173 * element * (minimum(top) - zmin) / (nz * element) / maximum(vp)
    steps = ceil(Int, duration / dt)
    data, out = joinpath(directory, "DATA"), joinpath(directory, "OUTPUT_FILES")
    mesh, tomography = joinpath(data, "meshfem3D_files"), joinpath(data, "tomo_files")
    description = string((; element, margin, refine, nex, ney, nz, dt, steps, source, force, receivers, nproc,
        signal=hash(signal.(0:0.05:duration)), model=hash(map(m -> round.(m; digits=3), model)), top=hash(round.(top; digits=3))))
    record, log = joinpath(directory, "description.txt"), joinpath(out, "output_solver.txt")
    finished() = isfile(log) && occursin("End of the simulation", read(log, String))
    @printf("SPECFEM3D: %d x %d x %d elements of %.0f m, DT %.5f s, %d steps, %d ranks\n", nex, ney, nz, element, dt, steps, prod(nproc))
    if !(finished() && isfile(record) && read(record, String) == description)
        foreach(mkpath, (mesh, tomography, out, joinpath(directory, "DATABASES_MPI")))
        isfile(log) && rm(log)
        open(io -> foreach(h -> @printf(io, "%.6f\n", h), top), joinpath(mesh, "interface_top.dat"), "w")     # x fastest
        write(joinpath(mesh, "interfaces.dat"), "# number of interfaces\n 1\n",
            "# SUPPRESS_UTM_PROJECTION NXI NETA LONG_MIN LAT_MIN SPACING_XI SPACING_ETA\n",
            " .true. $(nex + 1) $(ney + 1) $(_sf3(xmin)) $(_sf3(ymin)) $(_sf3(element)) $(_sf3(element))\n interface_top.dat\n",
            "# number of spectral elements in the vertical direction\n $nz\n")
        write(joinpath(mesh, "Mesh_Par_file"), """
        LATITUDE_MIN                    = $(_sf3(ymin))
        LATITUDE_MAX                    = $(_sf3(ymax))
        LONGITUDE_MIN                   = $(_sf3(xmin))
        LONGITUDE_MAX                   = $(_sf3(xmax))
        DEPTH_BLOCK_KM                  = $(_sf3(-zmin / 1e3))
        UTM_PROJECTION_ZONE             = 11
        SUPPRESS_UTM_PROJECTION         = .true.
        INTERFACES_FILE                 = interfaces.dat
        CAVITY_FILE                     = no_cavity.dat
        NEX_XI                          = $nex
        NEX_ETA                         = $ney
        NPROC_XI                        = $(nproc[1])
        NPROC_ETA                       = $(nproc[2])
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
        # one more node on each side, same values: SPECFEM3D extrapolates over the first cell outside the file, then keeps the edge value
        around(n) = clamp.(0:n+1, 1, n); fine = map(model) do m; r = _sf3Refine(m, axes, refine); r[map(around, size(r))...]; end
        X, Y, Z = map(a -> range(a[1] - h / refine, a[end] + h / refine; length=(length(a) - 1) * refine + 3), axes)
        open(joinpath(tomography, "tomography_model.xyz"), "w") do io
            @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n%.3f %.3f %.3f\n%d %d %d\n", X[1], Y[1], Z[1], X[end], Y[end], Z[end],
                step(X), step(Y), step(Z), length(X), length(Y), length(Z))
            @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", extrema(fine[2])..., extrema(fine[3])..., extrema(fine[1])...)
            for k in eachindex(Z), j in eachindex(Y), i in eachindex(X)
                @printf(io, "%.3f %.3f %.3f %.3f %.3f %.3f\n", X[i], Y[j], Z[k], fine[2][i, j, k], fine[3][i, j, k], fine[1][i, j, k])
            end
        end
        write(joinpath(data, "Par_file"), _sf3Parameters(read(joinpath(root, "DATA", "Par_file"), String), Dict(
            "SUPPRESS_UTM_PROJECTION" => ".true.", "NPROC" => string(prod(nproc)), "NSTEP" => string(steps),
            "DT" => @sprintf("%.10f", dt), "MODEL" => "default", "TOPOGRAPHY" => ".false.", "TOMOGRAPHY_PATH" => "./DATA/tomo_files/",
            "ATTENUATION" => ".false.", "PML_CONDITIONS" => ".false.", "STACEY_ABSORBING_CONDITIONS" => ".true.",
            "STACEY_INSTEAD_OF_FREE_SURFACE" => ".false.", "USE_SOURCES_RECEIVERS_Z" => ".true.",
            "USE_FORCE_POINT_SOURCE" => ".true.", "USE_RICKER_TIME_FUNCTION" => ".false.", "USE_EXTERNAL_SOURCE_FILE" => ".true.",
            "SAVE_SEISMOGRAMS_DISPLACEMENT" => ".true.", "SAVE_SEISMOGRAMS_VELOCITY" => ".false.",
            "SAVE_SEISMOGRAMS_ACCELERATION" => ".false.", "MOVIE_SURFACE" => ".false.", "MOVIE_VOLUME" => ".false.",
            "NTSTEP_BETWEEN_OUTPUT_INFO" => "500", "LOCAL_PATH" => "./DATABASES_MPI")))
        stf = joinpath(data, "source_time_function.txt")
        open(io -> foreach(it -> @printf(io, "%.10e\n", signal((it - 1) * dt)), 1:steps), stf, "w")
        write(joinpath(data, "FORCESOLUTION"), """
        FORCE  001
        time shift:     0.0000
        f0:             1.0
        latorUTM:       $(source[2])
        longorUTM:      $(source[1])
        depth:          $(source[3])
        source time function:            0
        factor force source:             $force
        component dir vect source E:     0.0
        component dir vect source N:     0.0
        component dir vect source Z_UP:  1.0
        $stf
        """)
        open(joinpath(data, "STATIONS"), "w") do io
            for (i, r) in enumerate(receivers)
                @printf(io, "R%03d FX %.4f %.4f 0.0 %.4f\n", i, r[2], r[1], r[3])
            end
        end
        run || return nothing
        mpirun = split(get(ENV, "SPECFEM3D_MPIRUN", isfile("/opt/homebrew/bin/mpirun") ? "/opt/homebrew/bin/mpirun" : "mpirun"))
        for exe in ("xmeshfem3D", "xgenerate_databases", "xspecfem3D")
            seconds = @elapsed success(pipeline(Cmd(`$mpirun -np $(prod(nproc)) $(joinpath(root, "bin", exe))`; dir=directory);
                stdout=joinpath(out, "$exe.log"), stderr=joinpath(out, "$exe.err")))       # judged by SPECFEM's own log below
            @printf("  %s: %.0f s\n", exe, seconds); flush(stdout)
        end
        finished() || error("SPECFEM3D did not finish: see $out")
        write(record, description)
    end
    times = Float64[]; u = zeros(0, 3, 0)
    for i in eachindex(receivers), c in 1:3
        hits = filter(f -> occursin(Regex("^FX\\.R$(lpad(i, 3, '0'))\\..X$("XYZ"[c])\\.semd\$"), f), readdir(out))
        length(hits) == 1 || error("receiver $i, component $c: $(length(hits)) seismograms in $out")
        trace = [parse.(Float64, split(l)) for l in eachline(joinpath(out, only(hits))) if !isempty(strip(l))]
        isempty(times) && (times = first.(trace); u = zeros(length(times), 3, length(receivers)))
        u[:, c, i] .= last.(trace)
    end
    times, u
end
