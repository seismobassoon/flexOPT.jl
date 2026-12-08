# dev/paleoCMT/lib/paleoInversion.jl
#
# 1. Grid search: source node (lat, lon, depth) × source half-duration × double couple, misfit
#    = 1 − weighted mean normalised cross-correlation, free time shift per trace (the scans have no
#    absolute time).  Fast: cc of any mechanism is a linear combination of the 6 elementary cc's,
#    and its normalisation uses the windowed 6×6 energy matrix at every lag.
# 2. Linear moment-tensor inversion (deviatoric or full) at the best node, with the time shifts of
#    the best double couple, on the traces whose amplitudes are calibrated (units "mm"); the other
#    traces only enter through their shape (grid search).

using LinearAlgebra, Printf

"Data window of a trace, filtered and normalised; also returns its filtered physical version (mm) and norm."
function prepareData(tr; fmin, fmax)
    xf = bandpass(tr.x, 1.0; fmin=fmin, fmax=fmax)
    mm = tr.units == "rel" ? xf : xf .* tr.scale
    nrm = norm(xf)
    return (xn=xf ./ (nrm + 1e-30), xmm=mm, n=length(xf))
end

"""
    elementaryCC(G, tg, dat, t0, lag; lstep=2) -> (ck::6×nlag, Gl::nlag×6×6, lags)

Synthetic window aligned at `t0` (time after origin of the first data sample for zero shift),
cross-correlated with the normalised data at shifts `-lag:lstep:lag`.
"""
function elementaryCC(G, tg, dat, t0, lag; lstep=2)
    n = dat.n; L = round(Int, lag)
    tw = t0 - L .+ (0:n+2L-1)
    seg = Matrix(permutedims(hcat([interp1(collect(tw), tg, G[:, k]) for k in 1:6]...)))   # 6 × (n+2L)
    for (j, x) in enumerate(tw)                                      # zero outside the synthetic span
        (x < tg[1] || x > tg[end]) && (seg[:, j] .= 0)
    end
    lags = collect(-L:lstep:L); nl = length(lags)
    ck = zeros(6, nl); Gl = zeros(nl, 6, 6)
    # cumulative products for the windowed energies
    C = zeros(6, 6, n + 2L + 1)
    for i in 1:6, j in i:6
        acc = 0.0
        for s in 1:n+2L
            acc += seg[i, s] * seg[j, s]; C[i, j, s+1] = acc
        end
        C[j, i, :] .= C[i, j, :]
    end
    for (il, l) in enumerate(lags)
        s0 = l + L                                                    # 0-based start of the window
        for k in 1:6
            ck[k, il] = dot(view(seg, k, s0+1:s0+n), dat.xn)
        end
        Gl[il, :, :] .= C[:, :, s0+n+1] .- C[:, :, s0+1]
    end
    return ck, Gl, lags, seg
end

"Double-couple grid (code order MTs, unit moment)."
function dcGrid(; dstrike=20, ddip=15, drake=30, dipmin=30)
    S = Float64[]; D = Float64[]; R = Float64[]
    for s in 0:dstrike:359, d in dipmin:ddip:90, r in -180:drake:179
        push!(S, s); push!(D, d); push!(R, r)
    end
    M = vcat([collect(doubleCouple(strike=S[i], dip=D[i], rake=R[i], M0=1.0))' for i in eachindex(S)]...)
    return (strike=S, dip=D, rake=R, M=M)
end

"For one node: best mechanism and per-trace cc / lag. `E` = vector of (ck, Gl, lags, seg) per trace."
function scoreNode(E, grid, traces)
    nm = size(grid.M, 1)
    w = [tr.weight for tr in traces]; w ./= sum(w)
    tot = zeros(nm); per = zeros(nm, length(traces)); lagsel = zeros(Int, nm, length(traces))
    for (it, (ck, Gl, lags, _)) in enumerate(E)
        num = grid.M * ck                                             # nm × nlag
        den = similar(num)
        for il in axes(Gl, 1)
            MG = grid.M * Gl[il, :, :]
            den[:, il] .= sqrt.(max.(vec(sum(MG .* grid.M; dims=2)), 0.0)) .+ 1e-30
        end
        c = num ./ den
        if traces[it].polarityFree
            c = abs.(c)
        end
        for m in 1:nm
            j = argmax(view(c, m, :)); per[m, it] = c[m, j]; lagsel[m, it] = lags[j]
        end
        tot .+= w[it] .* per[:, it]
    end
    j = argmax(tot)
    return (misfit=1 - tot[j], imech=j, cc=per[j, :], lags=lagsel[j, :])
end

"""
    linearMT(E, traces, dats, lags; deviatoric=true) -> (M (code order, N·m), varred)

Least squares on the calibrated traces (units "mm"), synthetic windows taken at the
grid-search shifts.  Unit of the elementary seismograms = 1e18 N·m.
"""
function linearMT(E, traces, dats, lags; deviatoric=true)
    rows = Matrix{Float64}[]; rhs = Vector{Float64}[]
    for (it, tr) in enumerate(traces)
        tr.units == "mm" || continue
        ck, Gl, ls, seg = E[it]; n = dats[it].n; L = (size(seg, 2) - n) ÷ 2
        s0 = lags[it] + L
        A = Matrix(seg[:, s0+1:s0+n]')                               # n × 6
        wgt = 1 / (norm(dats[it].xmm) + 1e-30)
        push!(rows, A .* wgt); push!(rhs, dats[it].xmm .* wgt)
    end
    isempty(rows) && return (M=nothing, varred=NaN, n=0)
    A = vcat(rows...); b = vcat(rhs...)
    if deviatoric        # Mφφ = -(Mrr + Mθθ): parameters (Mrr, Mrθ, Mrφ, Mθθ, Mθφ)
        P = zeros(6, 5); P[1, 1] = 1; P[2, 2] = 1; P[3, 3] = 1; P[4, 4] = 1; P[5, 5] = 1; P[6, 1] = -1; P[6, 4] = -1
        m5 = (A * P) \ b; m = P * m5
    else
        m = A \ b
    end
    vr = 1 - norm(b - A * m)^2 / norm(b)^2
    return (M=m .* 1e18, varred=vr, n=length(rows))
end

"Scalar moment (N·m) and Mw of a moment tensor in code order."
function momentMagnitude(M)
    Mrr, Mrt, Mrp, Mtt, Mtp, Mpp = M
    T = [Mrr Mrt Mrp; Mrt Mtt Mtp; Mrp Mtp Mpp]
    ev = eigvals(Symmetric(T))
    M0 = (maximum(ev) - minimum(ev)) / 2
    return M0, 2 / 3 * (log10(M0) - 9.1)
end

"""
    runGrid(cat, cfg, traces) -> result NamedTuple

Loop over nodes × half-durations; keeps the misfit cube, the best mechanism per node and the
elementary data at the global best (for the linear inversion and the figures).
"""
function runGrid(cat, cfg, traces; verbose=true)
    g = cfg["grid"]; f = cfg["filter"]
    lons, lats = Float64.(g["lons"]), Float64.(g["lats"])
    deps = Float64.(get(g, "depths", cat.depths)); hds = Float64.(get(cfg["source"], "half_durations", [0.0]))
    mg = get(cfg, "mechanisms", Dict()); grid = dcGrid(; dstrike=get(mg, "dstrike", 20), ddip=get(mg, "ddip", 15),
                                                      drake=get(mg, "drake", 30), dipmin=get(mg, "dipmin", 30))
    dats = [prepareData(tr; fmin=f["fmin"], fmax=f["fmax"]) for tr in traces]
    nt = round(Int, get(f, "tmax", 2400.0))
    mis = fill(NaN, length(deps), length(lats), length(lons), length(hds))
    mech = zeros(length(deps), length(lats), length(lons), length(hds), 3)
    best = (misfit=Inf,)
    t0 = time()
    for (id, dep) in enumerate(deps), (ia, la) in enumerate(lats), (io, lo) in enumerate(lons)
        # Green's functions of every trace for all half-durations (spectra evaluated once)
        GG = Any[]
        for tr in traces
            push!(GG, elementary(cat, tr, (la, lo, dep); halfDurations=hds, fmin=f["fmin"], fmax=f["fmax"], nt=nt))
        end
        for (ih, hd) in enumerate(hds)
            E = Any[]
            for (it, tr) in enumerate(traces)
                Δ, _ = distAz(la, lo, tr.lat, tr.lon)
                tg, G = GG[it][ih]
                t0w = travelTime(tr.phase, Δ) - tr.phaseOffset          # origin time of the first data sample
                push!(E, elementaryCC(G, tg, dats[it], t0w, tr.lag))
            end
            r = scoreNode(E, grid, traces)
            mis[id, ia, io, ih] = r.misfit
            mech[id, ia, io, ih, :] .= (grid.strike[r.imech], grid.dip[r.imech], grid.rake[r.imech])
            if r.misfit < best.misfit
                best = (misfit=r.misfit, depth=dep, lat=la, lon=lo, halfDuration=hd, strike=grid.strike[r.imech],
                        dip=grid.dip[r.imech], rake=grid.rake[r.imech], cc=r.cc, lags=r.lags, E=E,
                        Mdc=grid.M[r.imech, :])
            end
            verbose && @printf("h=%4.0fs z=%4.1f lat=%5.2f lon=%6.2f  misfit %.3f  (%3.0f/%2.0f/%4.0f)  [%.0f s]\n",
                               hd, dep, la, lo, r.misfit, mech[id, ia, io, ih, 1], mech[id, ia, io, ih, 2], mech[id, ia, io, ih, 3], time() - t0)
        end
    end
    lin = linearMT(best.E, traces, dats, best.lags; deviatoric=get(cfg["source"], "deviatoric", true))
    return (misfit=mis, mech=mech, lons=lons, lats=lats, depths=deps, halfDurations=hds, best=best, linear=lin, dats=dats)
end
