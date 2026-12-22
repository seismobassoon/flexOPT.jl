# W2: kernels on the fly, integrated over the voxels; one HDF5 file per event.
# JLD2 writes HDF5; in h5py / MATLAB the matrices are (data, unknowns).
weEv = weEvents(CFG, weR)
weDir = joinpath(CFG.outDir, "A"); mkpath(weDir)
if weJob in (0, 1)
    jldopen(joinpath(CFG.outDir, "voxels.h5"), "w") do io
        io["bounds"] = weVox.bounds            # r1, r2 (km), lat1, lat2, lon1, lon2 (deg)
        io["volume_km3"] = weVox.volume
        io["parameter"] = vcat(fill(1, weVox.n), fill(2, weVox.n))   # 1: dlnVp, 2: dlnVs
        io["voxel"] = vcat(1:weVox.n, 1:weVox.n)
        io["config"] = string(CFG)
        io["commit"] = String(readchomp(`git -C $flexopt_root rev-parse HEAD`))
    end
end
weRec = loadSGTs(CFG, weVox, :force, weR); weSrc = nothing
for (ie, e) in enumerate(weEv)
    weJob in (0, ie) || continue
    file = joinpath(weDir, e.id * ".h5")
    isfile(file) && (println(e.id, ": already done"); continue)
    if isnothing(weSrc) || weSrc.rs != e.S.r
        global weSrc = nothing; GC.gc(); global weSrc = loadSGTs(CFG, weVox, :moment, e.S.r)
    end
    println(e.id)
    out = eventRows(CFG, weVox, weModel, weSrc, weRec, e.S, e.M, e.data)
    num(x) = ismissing(x) ? NaN : Float64(x)
    jldopen(file * ".tmp", "w") do io
        io["A_dT"] = out.AT                    # s
        CFG.amplitude && (io["A_dlnA"] = out.AA)
        io["dT_s"] = [num(r.dT_s) for r in e.rows]; io["sigma_dT_s"] = [num(r.sigma_dT_s) for r in e.rows]
        io["dlnA"] = [num(r.dlnA) for r in e.rows]; io["sigma_dlnA"] = [num(r.sigma_dlnA) for r in e.rows]
        io["window_s"] = [w for r in e.rows, w in (:win_start_s, :win_end_s)] |> x -> [Float64(getproperty(e.rows[i], x[i, j])) for j in 1:2, i in axes(x, 1)]
        for c in (:net, :sta, :component, :phase, :group)
            io[string(c)] = [string(coalesce(getproperty(r, c), "")) for r in e.rows]
        end
    end
    mv(file * ".tmp", file; force=true); println("  -> ", file)
end
