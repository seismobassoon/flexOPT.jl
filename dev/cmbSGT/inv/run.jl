# dev/cmbSGT/inv/run.jl   (Claude, 31 Dec 2026)
#   julia --project=. -t N dev/cmbSGT/inv/run.jl tables|ref|kernels key=value ...
# tables   dilatation of every event (4 tensor components) and of the vertical receiver on (r, θ), one frequency at a time from the 1 Hz basis
# ref      adjoint solution at the event radii (surface receiver), low l only: synthetic PKIKP for the normalisation
# kernels  for event ie: K[time, cell, trace] = scattered power per unit scattering strength over the PKIKP energy (sum over sub-points)
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "..", "lib", "seismograms.jl")); include(joinpath(@__DIR__, "scatterKernels.jl"))
using DelimitedFiles
stage = ARGS[1]; opt = Dict(split(a, "="; limit=2) for a in ARGS[2:end]); S_(k, d) = get(opt, k, d); F_(k, d) = parse(Float64, get(opt, k, string(d)))
O = S_("out", "/gpfs/scratch/nobuaki/cmb_inv/2010pkp"); basis = S_("basis", "/gpfs/scratch/nobuaki/cmb_sgt/basis1Hz/freq"); tlen = 2048.0; ωI = log(1e4) / tlen; R = 6371.0
ks = haskey(opt, "ks") ? parse.(Int, split(opt["ks"], ",")) : collect(1024:2:2048); θg = collect(0.0:0.1:180.0)                       # every 2nd frequency: record of 1024 s, later arrivals fold back with power 1e-4
rad_km = [3492.0, 3516, 3542, 3566, 3592, 3616, 3642, 3666, 3730, 3830, 3930, 4030, 4130, 4230, 4330, 4430]; wrad = [fill(25.0, 8); fill(100.0, 8)]
layerOf = [fill(1, 8); fill(2, 4); fill(3, 4)]
ev, _ = readdlm(joinpath(O, "moment_tensors.csv"), ','; header=true); evid = string.(ev[:, 1]); nev = length(evid); depth = Float64.(ev[:, 4])
fineset = S_("set", "power") == "fine"; pre = fineset ? "f_" : ""                  # set=fine: 0.02° and four radii near the CMB, for gradient.jl
if fineset; global θg = collect(0.0:0.02:180.0); global rad_km = [3492.0, 3520, 3570, 3640]; end
ramp(f) = f < 0.5 ? 0.0 : f < 0.6 ? 0.5 - 0.5cospi((f - 0.5) / 0.1) : f <= 0.9 ? 1.0 : f < 1.0 ? 0.5 + 0.5cospi((f - 0.9) / 0.1) : 0.0
save(f, A) = (open(io -> write(io, A), f * ".part", "w"); mv(f * ".part", f; force=true))
rd(T, f, dims...) = (A = Array{T}(undef, dims...); open(io -> read!(io, A), f); A)
"PKIKP of the synthetic: time of its power peak, energy (-3 to +10 s), peak, shift from the expected time."
function reference(refs, e, rs, R, Δ, az, M, f, amp, ωI, tp0)
    nk = length(f); uz = zeros(ComplexF64, nk)
    Threads.@threads for i in 1:nk; uz[i] = verticalFromForce(view(refs[i], :, :, e), rs, R, Δ, az, M; l1=round(Int, 2π * f[i] * 126), l2=10^6); end
    tt = tp0 .+ (-12.0:0.1:16.0); env = zeros(length(tt))
    for (n, t) in enumerate(tt); z = 0.0im; for i in 1:nk; z += amp[i] * uz[i] * cis(2π * f[i] * t); end; env[n] = abs2(z) * exp(2ωI * t); end
    ip = argmax(view(env, 1:241)); return tt[ip], 0.1 * sum(view(env, max(1, ip - 30):min(length(env), ip + 100))), maximum(env), tt[ip] - tp0
end

"K[time, unknown] += scattered power of every sub-point (one thread per set of cells)."
function scatter!(K, S::Array{ComplexF32,4}, RR::Array{ComplexF32,3}, Ex, dmp, pts, sp, sla, slo, wr, area, layerOf, ncell)
    nr, nk, nθ = size(RR); nt = length(dmp)
    Threads.@threads for ch in 1:4Threads.nthreads()
        P = zeros(ComplexF32, nr, nk); H = zeros(ComplexF32, nr, nt)
        for c in ch:4Threads.nthreads():ncell, q in 16(c-1)+1:16c
            _, a, b = pts[q]; iR = clamp(round(Int, rad2deg(distAz(sla, slo, a, b)[1]) * 10) + 1, 1, nθ); iS, m = sp[q]; m1, m2, m3, m4 = m
            @inbounds for i in 1:nk; @simd ivdep for ir in 1:nr
                P[ir, i] = (m1 * S[ir, i, iS, 1] + m2 * S[ir, i, iS, 2] + m3 * S[ir, i, iS, 3] + m4 * S[ir, i, iS, 4]) * RR[ir, i, iR]
            end; end
            mul!(H, P, Ex)
            @inbounds for it in 1:nt, ir in 1:nr; K[it, (layerOf[ir]-1)*ncell+c] += abs2(H[ir, it]) * wr[ir] * area[c] * dmp[it]; end
        end
    end
end

if stage == "tables"
    missing_ = [k for k in ks if !isfile(joinpath(basis, @sprintf("w%05d.jld2", k)))]; isempty(missing_) || error("$(length(missing_)) basis files missing: $(missing_[1:min(end,5)])")
    z = load(joinpath(basis, @sprintf("w%05d.jld2", ks[1]))); r_km = z["r_km"]; dg = z["depth_km"]; ir = [findfirst(==(r), r_km) for r in rad_km]; izs = [argmin(abs.(dg .- d)) for d in depth]
    L2(k) = ceil(Int, 2π * k / tlen * 4480 / 12.6 * 1.15) + 80; X = legendreX(L2(2048), θg)
    nr, nθ = length(ir), length(θg); SS = zeros(ComplexF32, nr, length(ks), nθ, 4, nev); RR = zeros(ComplexF32, nr, length(ks), nθ); t0 = time(); n = Threads.Atomic{Int}(0)
    Threads.@threads :greedy for i in eachindex(ks)
        x = load(joinpath(basis, @sprintf("w%05d.jld2", ks[i]))); l2 = L2(ks[i])
        r, s = dilatationFromBasis(x["Q"], x["C"], x["rsgt"], ir, r_km, R, izs, dg[izs], X, round(Int, 0.93l2), l2); x = nothing
        RR[:, i, :] .= r; SS[:, i, :, :, :] .= s
        Threads.atomic_add!(n, 1) % 32 == 0 && (@printf("  %d/%d, %.0f s\n", n[], length(ks), time() - t0); flush(stdout))
    end
    lay(A, p...) = fineset ? permutedims(A, p) : A                                # fine: frequency first
    save(joinpath(O, pre * "recv.bin"), lay(RR, 2, 3, 1)); for e in 1:nev; save(joinpath(O, pre * "src_$(evid[e]).bin"), lay(SS[:, :, :, :, e], 2, 4, 3, 1)); end
    println("tables done in $(time() - t0) s, finite: $(all(isfinite, RR) && all(isfinite, SS))")
elseif stage == "ref"
    h = F_("h", 0.25); sys = sgtSystems("PREM", "OPT5", h; nearRows=:clippedFamily); gamma = sourceGammaStencils(only(filter(c -> c.name == "OPT5", shConfigs)); verbose=false)
    p = sortperm(depth; rev=true); rs = R .- depth[p]; Lr(k) = ceil(Int, 2π * k / tlen * 172) + 20
    u = unique(rs); chunk, nchunk = Int(F_("chunk", 0)), Int(F_("nchunk", 1)); mine = ks[1+chunk:nchunk:end]
    sink(i, rad) = save(joinpath(O, "ref", @sprintf("w%05d.bin", mine[i])), rad[[findfirst(==(R - d), u) for d in depth], 1:16, :])
    mkpath(joinpath(O, "ref")); a = computeSGTRadial(sys; family=:force, rs_km=R, radii=u, ωs=[2π * k / tlen for k in mine], ωI=ωI, lmaxOf=ω -> Lr(round(Int, ω * tlen / 2π)), T=ComplexF64, gamma=gamma, sink=sink)
    println("ref done: $(a.nsys) systems, $(round((a.tsolve + a.teval) / 3600; digits=2)) core-hours")
elseif stage == "kernels"
    tr, hd = readdlm(joinpath(O, "data", "traces.csv"), ','; header=true); col(n) = Float64.(tr[:, findfirst(==(n), vec(hd))]); names = string.(tr[:, findfirst(==("event"), vec(hd))])
    model = planet1D.getSet1Dmodel!(:PREM); modulus = Float32[(iz = findfirst(i -> model.bottomRadius[i] <= r <= model.topRadius[i], 1:model.nzone); 2 * real(elasticMaterials(model, iz, r / R).A)) for r in rad_km]
    # cells: 3° bands of latitude, 4 x 4 sub-points
    cells = NTuple{4,Float64}[]; for la in -90.0:3.0:87.0; n = max(1, round(Int, 120 * cosd(la + 1.5))); for j in 1:n; push!(cells, (la, la + 3, -180 + 360 * (j - 1) / n, -180 + 360 * j / n)); end; end
    ncell = length(cells); writedlm(joinpath(O, "cells.csv"), [collect(c)[i] for c in cells, i in 1:4], ',')
    pts = [(ic, asind(sind(c[1]) + (sind(c[2]) - sind(c[1])) * (a - 0.5) / 4), c[3] + (c[4] - c[3]) * (b - 0.5) / 4) for (ic, c) in enumerate(cells) for a in 1:4 for b in 1:4]
    area = [deg2rad(c[4] - c[3]) * (sind(c[2]) - sind(c[1])) / 16 for c in cells]
    nr, nθ, nk = length(rad_km), length(θg), length(ks); f = ks ./ tlen; tw = collect(-46.0:1.0:6.0); nt = length(tw); RR = rd(ComplexF32, joinpath(O, "recv.bin"), nr, nk, nθ)
    refs = [(rdim = filesize(joinpath(O, "ref", @sprintf("w%05d.bin", k))) ÷ (16 * 16 * nev); permutedims(rd(ComplexF64, joinpath(O, "ref", @sprintf("w%05d.bin", k)), nev, 16, rdim), (2, 3, 1))) for k in ks]
    chunk, nchunk = Int(F_("chunk", 0)), Int(F_("nchunk", 1)); todo = filter(e -> !isfile(joinpath(O, "K_$(evid[e]).bin")), [e for e in 1:nev if any(==(evid[e]), names)][1+chunk:nchunk:end])   # chunks first: they may start at different times
    df = 2 / tlen; amp = Float32.(2 .* ramp.(f) .* df)                                # analytic signal of Σ_k over positive frequencies
    for e in todo
        t0 = time(); S = rd(ComplexF32, joinpath(O, "src_$(evid[e]).bin"), nr, nk, nθ, 4); M = Tuple(Float64.(ev[e, 7:12]) ./ 1e18); la, lo = geocentric(ev[e, 2]), Float64(ev[e, 3])
        js = findall(==(evid[e]), names); K = zeros(Float32, nt, 3ncell, length(js)); info = zeros(4, length(js))
        sp = map(pts) do (ic, a, b); Δ, az = distAz(la, lo, a, b); (clamp(round(Int, rad2deg(Δ) * 10) + 1, 1, nθ), Float32.(moment4(turned(M, az)))); end
        for (jj, j) in enumerate(js)
            sla, slo = geocentric(col("stlat")[j]), col("stlon")[j]; Δ, az = distAz(la, lo, sla, slo); tp0 = col("tref")[j]
            tp, E, pk, sh = reference(refs, e, R - depth[e], R, Δ, az, M, f, amp, ωI, tp0); info[:, jj] = [rad2deg(Δ), sh, E, pk]
            Ex = ComplexF32[amp[i] * cis(2π * mod(f[i] * (tp + t), 1.0)) for i in 1:nk, t in tw]; dmp = Float32[exp(2ωI * (tp + t)) / E for t in tw]
            scatter!(view(K, :, :, jj), S, RR, Ex, dmp, pts, sp, sla, slo, Float32.(modulus .^ 2 .* wrad .* rad_km .^ 2), Float32.(area), layerOf, ncell)
        end
        writedlm(joinpath(O, "Kinfo_$(evid[e]).csv"), hcat(js, info'), ','); save(joinpath(O, "K_$(evid[e]).bin"), K)
        @printf("event %s: %d traces, %.0f s, finite %s, PKIKP shift %.1f..%.1f s\n", evid[e], length(js), time() - t0, all(isfinite, K), extrema(info[2, :])...); flush(stdout)
    end
end
