# dev/cmbSGT/run.jl -- 1-D SGT solver in the l domain: checks, convergence, cost (README.md).
#   julia --project=. -t 8 dev/cmbSGT/run.jl STAGE [key=value ...]
# Stages:
#   check     l-domain solver against computeSGTDisk, same l, both families; then full l against the l cut
#   lconv     truncation error of the source–receiver rule against ε
#   hconv     convergence in h (against the finest h given)
#   cost      a full band to disk, one file per frequency (resumable), with timings and sizes
#   assembly  windowed (memory ∝ n) against dense zone assembly, matrix by matrix
#   seis      surface seismogram spectra by TSGT and by RSGT (compared with classic DSM by compareDSM.jl)
#   depthbasis  TSGT of any source depth from 2 P-SV + 1 SH solutions per (ω, l), against direct solutions
#   basis     compact SGTs for all source depths + surface receiver, one file per frequency (lib/sgtBasis1D.jl)
#   probe     time per (ω, l) and system sizes at a few high frequencies
# One line "RESULT ..." per number that matters; they are also appended to <out>/summary.txt.
include(joinpath(@__DIR__, "env.jl"))
stage = ARGS[1]; opt = Dict(split(a, "="; limit=2) for a in ARGS[2:end])
S_(k, d) = get(opt, k, d); F_(k, d) = parse(Float64, get(opt, k, string(d))); V_(k, d) = parse.(Float64, split(get(opt, k, d), ","))
outDir = S_("out", joinpath(flexopt_root, "dev", "cmbSGT", "outputs")); mkpath(outDir)
modelName = S_("model", "PREM"); scheme = S_("scheme", "OPT5"); tlen = F_("tlen", 2048.0)
nearRows = Symbol(S_("nearRows", "fallback")); ωI = -log(F_("omegai", 1e-2)) / tlen; ε = F_("eps", 1e-8); depth = F_("depth", 200.0)
# source=gamma: OPT's own source stencil Γ (order 4 with nearRows=clippedFamily); lagrange: as computeSGTDisk
gamma = S_("source", "lagrange") == "gamma" ? sourceGammaStencils(only(filter(c -> c.name == scheme, shConfigs)); verbose=false) : nothing
function result(s)
    println("RESULT ", s); flush(stdout)
    open(io -> println(io, stage, " | ", s), joinpath(outDir, "summary.txt"), "a")
end
fams(R) = ((:moment, R - depth), (:force, R))
sci(x) = @sprintf("%.2e", x)
rel(a, b) = maximum(maximum(abs, view(a, ip, :, :) .- view(b, ip, :, :)) / maximum(abs, view(b, ip, :, :)) for ip in axes(b, 1))
"Relative L2 over pairs, radii and angles (each pair normalised by its own norm, worst pair)."
relL2(a, b) = maximum(norm(view(a, ip, :, :) .- view(b, ip, :, :)) / norm(view(b, ip, :, :)) for ip in axes(b, 1))
snap(f) = 2π * round(Int, f * tlen) / tlen
t0 = time()

if stage == "check"
    h = F_("h", 10.0); fs = V_("f", "0.01,0.02"); radii = collect(3500.0:F_("dr", 80.0):3980.0); θ = collect(0.0:F_("dth", 10.0):180.0)
    sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R
    result("$(modelName) $(scheme) h=$(h): systems built in $(round(time() - t0; digits=1)) s")
    for (fam, rs) in fams(R)
        ωs = snap.(fs); cut(ω) = lcutSourceReceiver(sys.model, ω, rs, maximum(radii); ε=ε)
        a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=ωs, ωI=ωI, lmaxOf=cut, T=ComplexF64, verbose=false)
        kw = (family=fam, rs_km=rs, radii=radii, θdeg=θ, tlen=tlen, fmax=maximum(fs), omegaiTlen=exp(-ωI * tlen), ωlist=ωs, p=sys.p,
              anelastic=sys.an, lcap=10^6, verbose=false)
        t1 = time(); d = computeSGTDisk(sys.psv, sys.sh, sys.model; lmaxOf=cut, kw...); t2 = time()
        full = S_("full", "1") == "1" ? computeSGTDisk(sys.psv, sys.sh, sys.model; lmaxOf=ω -> ceil(Int, ω * R / 2.5) + 250, kw...) : nothing
        for (i, f) in enumerate(fs)
            s, u = radialToDisk(a.rad[i], radii, R, rs, fam, θ)
            result("$(fam) f=$(f) Hz lcut=$(a.lmax[i]): against computeSGTDisk, same l: strain $(sci(rel(s, d.strain[i, :, :, :]))), " *
                   "displacement $(sci(rel(u, d.disp[i, :, :, :])))" *
                   (isnothing(full) ? "" : "; against full l=$(full.lmax[i]): strain $(sci(rel(s, full.strain[i, :, :, :])))"))
        end
        result("$(fam): $(a.nsys) (ω,l); solve $(round(1e3a.tsolve / a.nsys; digits=3)) ms per (ω,l), evaluation $(round(1e3a.teval / a.nsys; digits=3)) ms; " *
               "computeSGTDisk $(round(1e3 * (t2 - t1) / a.nsys; digits=2)) ms per (ω,l) with $(length(θ)) angles")
    end
elseif stage == "lconv"
    h = F_("h", 5.0); fs = V_("f", "0.05,0.1,0.2"); radii = collect(3500.0:80.0:3980.0); θ = collect(0.0:2.0:180.0)
    sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R
    for (fam, rs) in fams(R), f in fs
        ω = snap(f); cut(e) = lcutSourceReceiver(sys.model, ω, rs, maximum(radii); ε=e)
        a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=[ω], ωI=ωI, lmaxOf=_ -> cut(1e-14), T=ComplexF64, verbose=false)
        ref, _ = radialToDisk(a.rad[1], radii, R, rs, fam, θ)
        for e in (1e-3, 1e-4, 1e-6, 1e-8, 1e-10)
            s, _ = radialToDisk(a.rad[1], radii, R, rs, fam, θ; lmax=cut(e))
            result("$(fam) f=$(f) Hz ε=$(e): lcut=$(cut(e)) (reference l=$(a.lmax[1])), max error $(sci(rel(s, ref)))")
        end
    end
elseif stage == "hconv"
    hs = sort(V_("h", "10,5,2.5,1.25"); rev=true); fs = V_("f", "0.05,0.1,0.2"); radii = collect(3495.0:40.0:3975.0); θ = collect(0.0:2.0:180.0)
    sols = Dict{Tuple{Float64,Symbol,Float64},Array{ComplexF64,3}}()
    for h in reverse(hs)
        tb = time(); sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; tb = time() - tb
        for (fam, rs) in fams(R)
            a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=snap.(fs), ωI=ωI, T=ComplexF64, verbose=false,
                                 gamma=gamma, lmaxOf=ω -> lcutSourceReceiver(sys.model, ω, rs, maximum(radii); ε=ε))
            for (i, f) in enumerate(fs); sols[(h, fam, f)] = radialToDisk(a.rad[i], radii, R, rs, fam, θ)[1]; end
            for f in fs
                h == hs[end] && continue
                result("$(scheme) $(fam) f=$(f) Hz h=$(h): strain error against h=$(hs[end]): L2 $(sci(relL2(sols[(h, fam, f)], sols[(hs[end], fam, f)])))")
            end
            result("$(scheme) $(fam) h=$(h): solve $(round(1e3a.tsolve / a.nsys; digits=3)) ms per (ω,l), systems $(round(tb; digits=1)) s, n(P-SV)=$(a.nP) kl=$(a.klP) ku=$(a.kuP)")
        end
        sys = nothing; GC.gc()
    end
elseif stage == "cost"
    h = F_("h", 2.5); f1, f2 = F_("fmin", 0.05), F_("fmax", 0.2); dr = F_("dr", 5.0); radii = collect(3480.0:dr:3980.0)
    tb = time(); sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; result("$(modelName) $(scheme) h=$(h): systems built in $(round(time() - tb; digits=1)) s")
    ks = ceil(Int, f1 * tlen):floor(Int, f2 * tlen)
    for (fam, rs) in fams(R)
        dir = joinpath(outDir, @sprintf("%s_%s_%s_h%g_rs%.1f", modelName, scheme, fam === :moment ? "TSGT" : "RSGT", h, rs)); mkpath(dir)
        file(k) = joinpath(dir, @sprintf("w%05d.jld2", k)); todo = [k for k in ks if !isfile(file(k))]
        isempty(todo) && (result("$(fam): already complete in $(dir)"); continue)
        cut(ω) = lcutSourceReceiver(sys.model, ω, rs, maximum(radii); ε=ε)
        sink(i, rad) = (tmp = file(todo[i]) * ".part"; jldsave(tmp; rad=rad, k=todo[i], ω=2π * todo[i] / tlen, ωI=ωI, r_km=radii, R=R, rs_km=rs,
                        family=String(fam), tlen=tlen, model=modelName, scheme=scheme, h=h, eps=ε); mv(tmp, file(todo[i]); force=true))
        a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=[2π * k / tlen for k in todo], ωI=ωI, lmaxOf=cut, sink=sink, gamma=gamma)
        bytes = sum(filesize(file(k)) for k in ks)
        result("$(fam) rs=$(rs): $(length(todo)) frequencies $(f1)-$(f2) Hz, lmax $(minimum(a.lmax))..$(maximum(a.lmax)), $(a.nsys) (ω,l), wall $(round(a.wall; digits=1)) s on " *
               "$(Threads.nthreads()) threads, core-hours $(round((a.tsolve + a.teval) / 3600; digits=3)) (solve $(round(1e3a.tsolve / a.nsys; digits=2)) ms, evaluation $(round(1e3a.teval / a.nsys; digits=2)) ms per (ω,l)), " *
               "$(length(radii)) radii, $(round(bytes / 1e9; digits=2)) GB -> $(dir)")
    end
elseif stage == "assembly"
    h = F_("h", 2.5); model = planet1D.getSet1Dmodel!(Symbol(modelName))
    t1 = time(); w = sgtSystems(modelName, scheme, h; nearRows=nearRows); t2 = time()
    d = sgtSystems(modelName, scheme, h; nearRows=nearRows, windowed=false); t3 = time()
    for (name, a, b) in (("PSV", w.psv, d.psv), ("SH", w.sh, d.sh), ("PSV 1/Q", w.an.psv.q1, d.an.psv.q1), ("PSV 1/Q^2", w.an.psv.q2, d.an.psv.q2),
                         ("SH 1/Q", w.an.sh.q1, d.an.sh.q1), ("SH 1/Q^2", w.an.sh.q2, d.an.sh.q2)), key in (:T, :H0, :Hk, :HΛ, :Cpl)
        A, B = getfield(a, key), getfield(b, key); nrm = maximum(abs, B; init=0.0)
        result("$(name) $(key): max |windowed - dense| / max |dense| = $(sci(nrm == 0 ? maximum(abs, A; init=0.0) : maximum(abs, A - B) / nrm)), nonzeros $(nnz(dropzeros(A))) / $(nnz(dropzeros(B)))")
    end
    worst = maximum(maximum(abs, getfield(a, k) - getfield(b, k); init=0.0) / max(maximum(abs, getfield(b, k); init=0.0), 1e-300)
                    for (a, b) in ((w.psv, d.psv), (w.sh, d.sh), (w.an.psv.q1, d.an.psv.q1), (w.an.psv.q2, d.an.psv.q2), (w.an.sh.q1, d.an.sh.q1), (w.an.sh.q2, d.an.sh.q2))
                    for k in (:T, :H0, :Hk, :HΛ) if maximum(abs, getfield(b, k); init=0.0) > 0)
    worst < 1e-12 || error("windowed assembly differs from the dense one: $(worst)")
    result("n(P-SV)=$(size(w.psv.T, 1)): windowed $(round(t2 - t1; digits=1)) s (includes recipes and compilation), dense $(round(t3 - t2; digits=1)) s")
elseif stage == "seis"
    # surface seismogram spectra of one moment tensor, twice: TSGT read at the surface, RSGT read at the source radius
    include(joinpath(@__DIR__, "lib", "seismograms.jl"))
    h = F_("h", 1.25); f2 = F_("fmax", 0.2); θ = collect(10.0:5.0:140.0); ωs = [2π * k / tlen for k in 0:floor(Int, f2 * tlen)]
    sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; rs = R - depth
    cut(ω) = lcutSourceReceiver(sys.model, ω, rs, R; ε=ε); out = Dict{String,Any}("theta" => θ, "ω" => ωs, "ωI" => ωI, "tlen" => tlen, "h" => h)
    for (fam, r0, r1) in ((:moment, rs, R), (:force, R, rs))
        a = computeSGTRadial(sys; family=fam, rs_km=r0, radii=[r1], ωs=ωs, ωI=ωI, lmaxOf=cut, T=ComplexF64, gamma=gamma)
        out[String(fam)] = surfaceSpectra(a, fam, r0, r1, R, θ, SEIS_M, π / 2)
        result("seis $(fam) h=$(h) nearRows=$(nearRows) source=$(isnothing(gamma) ? "lagrange" : "gamma"): $(a.nsys) (ω,l), lmax $(maximum(a.lmax)), wall $(round(a.wall; digits=1)) s")
    end
    result("reciprocity: |RSGT - TSGT| / |TSGT| (all spectra, L2) = $(sci(norm(out["force"] - out["moment"]) / norm(out["moment"])))")
    jldsave(joinpath(outDir, "spectra.jld2"); out=out)
elseif stage == "depthbasis"
    # Below every source the field is regular at the centre: 2 P-SV solutions + 1 SH per (ω, l), the same for all source depths.
    # Basis from one source just above the stored zone; coefficients of each depth from its 3 highest stored radii only;
    # prediction of all the other radii against the direct solution. Fails (exit code) above `tol`.
    h = F_("h", 0.625); fs = V_("f", "0.05,0.1,0.2"); depths = V_("depths", "213,50,413,635"); tol = F_("tol", 1e-5)
    radii = collect(3485.0:F_("dr", 20.0):3965.0); θ = collect(0.0:2.0:180.0); worst = 0.0
    sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; ωs = snap.(fs); rb = F_("rb", 4000.0)
    cut = Dict(ω => lcutSourceReceiver(sys.model, ω, R - maximum(depths), maximum(radii); ε=ε) for ω in ωs)   # deepest source
    kw = (family=:moment, radii=radii, ωs=ωs, ωI=ωI, lmaxOf=ω -> cut[ω], T=ComplexF64, gamma=gamma, verbose=false)
    basis = computeSGTRadial(sys; rs_km=rb, kw...); nr = length(radii); top = nr-2:nr
    cols(x, js, l, kr) = vcat((x[:, js[1] .+ (0:js[2]-1) .+ js[2] * q, l+1] ./ (isodd(q) ? kr : 1.0) for q in 0:js[3]-1)...)   # value, derivative/k, ...
    rows(js) = vcat((top .+ nr * q for q in 0:js[3]-1)...)
    for d in depths
        a = computeSGTRadial(sys; rs_km=R - d, kw...)
        for (i, f) in enumerate(fs)
            rec = zero(a.rad[i]); cond2 = Float64[]; lm = a.lmax[i]
            for l in 0:lm, js in ((1, 4, 4), (17, 2, 2))                  # P-SV: 4 columns x (U, U', V, V'); SH: 2 columns x (W, W')
                l == 0 && js[1] == 17 && continue
                kr = max(l, 10) / 3700; M = cols(basis.rad[i], js, l, kr); T_ = cols(a.rad[i], js, l, kr)
                n = [max(norm(c), 1e-300) for c in eachcol(M)]; rk = js[1] == 17 ? 1 : 2          # l = 0: U and V decoupled, still 2
                Q = svd(M ./ n').U[:, 1:rk]; rw = rows(js); sc = [norm(Q[rw, j]) for j in 1:rk]
                rk == 2 && push!(cond2, cond(Q[rw, :] ./ sc')); X = Q * (Q[rw, :] \ T_[rw, :])
                for q in 0:js[3]-1; rec[:, js[1] .+ (0:js[2]-1) .+ js[2] * q, l+1] .= X[nr*q+1:nr*(q+1), :] .* (isodd(q) ? kr : 1.0); end
            end
            s1, u1 = radialToDisk(rec, radii, R, R - d, :moment, θ); s0, u0 = radialToDisk(a.rad[i], radii, R, R - d, :moment, θ)
            e = [norm(s1[ip, :, :] - s0[ip, :, :]) / norm(s0[ip, :, :]) for ip in axes(s0, 1)]; global worst = max(worst, maximum(e))
            comp = [maximum(e[ip] for (ip, (_, c)) in enumerate(sgtPairs(:moment).strain) if c == cc) for cc in 1:6]
            result("source $(d) km, f=$(f) Hz, h=$(h), l ≤ $(lm): strain predicted from the basis against the direct solution, L2, worst source component: " *
                   join(("$(STRAIN_NAMES[cc]) $(sci(comp[cc]))" for cc in 1:6), ", ") * "; condition of the 2x2 fit: median $(sci(sort(cond2)[end÷2])), max $(sci(maximum(cond2)))")
        end
    end
    result("worst error $(sci(worst)), tolerance $(tol)"); worst < tol || error("the depth basis does not hold")
elseif stage == "basis"
    # production: one file per frequency (resumable), frequencies k = first:step:last of the band; `check=1` compares with direct solutions
    isnothing(gamma) && error("stage basis needs source=gamma"); h = F_("h", 0.625); f1, f2 = F_("fmin", 0.0), F_("fmax", 0.2)
    chunk, nchunk = Int(F_("chunk", 0)), Int(F_("nchunk", 1)); radii = collect(3480.0:F_("dr", 2.0):F_("rtop", 4480.0)); depths = collect(0.625:F_("dz", 1.25):700.0)
    ks = [k for k in floor(Int, f1 * tlen)+1:floor(Int, f2 * tlen)][1+chunk:nchunk:end]; dir = joinpath(outDir, "freq"); mkpath(dir)
    file(k) = joinpath(dir, @sprintf("w%05d.jld2", k)); todo = [k for k in ks if !isfile(file(k))]; println("$(length(todo)) of $(length(ks)) frequencies to do")
    if !isempty(todo)
        tb = time(); sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; tb = time() - tb
        cut(ω) = max(lcutSourceReceiver(sys.model, ω, R - maximum(depths), maximum(radii); ε=ε), lcutSourceReceiver(sys.model, ω, R, maximum(radii); ε=ε))
        sink(i, x) = (tmp = file(todo[i]) * ".part"; jldsave(tmp; Q=x.Q, C=x.C, rsgt=x.rsgt, cond=x.cond, k=todo[i], ω=2π * todo[i] / tlen, ωI=ωI, r_km=radii,
                      depth_km=depths, R=R, tlen=tlen, model=modelName, scheme=scheme, h=h, eps=ε, nearRows=String(nearRows)); mv(tmp, file(todo[i]); force=true))
        a = computeSGTBasis(sys; radii=radii, depths=depths, ωs=[2π * k / tlen for k in todo], ωI=ωI, lmaxOf=cut, gamma=gamma, sink=sink)
        result("basis chunk $(chunk)/$(nchunk) h=$(h): $(length(todo)) frequencies k=$(todo[1])..$(todo[end]), lmax ≤ $(maximum(a.lmax)), $(a.nsys) (ω,l), wall $(round(a.wall; digits=0)) s, systems $(round(tb; digits=0)) s, " *
               "core-hours $(round((a.tsolve + a.teval) / 3600; digits=2)) (solve $(round(1e3a.tsolve / a.nsys; digits=1)), evaluation $(round(1e3a.teval / a.nsys; digits=1)) ms per (ω,l)), " *
               "$(round(sum(filesize(file(k)) for k in todo) / 1e9; digits=2)) GB, Lagrange readings (stored radii, depths) $(a.nlagrange), peak memory $(round(Sys.maxrss() / 2^30; digits=1)) GB")
        if S_("check", "0") == "1"
            θ = collect(0.0:2.0:180.0); worst = 0.0
            for k in todo
                x = load(file(k)); ω = x["ω"]; lm = size(x["Q"], 3) - 1; kw = (radii=radii, ωs=[ω], ωI=ωI, lmaxOf=_ -> lm, T=ComplexF64, gamma=gamma, verbose=false)
                for iz in (41, 131, 331, 511)          # away from interfaces: the direct forward Γ must not cross one
                    d = depths[iz]; b = computeSGTRadial(sys; family=:moment, rs_km=R - d, kw...)
                    e = relL2(radialToDisk(basisToRadial(x["Q"], x["C"], iz), radii, R, R - d, :moment, θ)[1], radialToDisk(b.rad[1], radii, R, R - d, :moment, θ)[1])
                    global worst = max(worst, e); result("check f=$(round(ω / 2π; digits=4)) Hz, source $(d) km: basis against direct TSGT, strain, worst pair L2 $(sci(e)); condition at rtop ≤ $(sci(maximum(x["cond"])))")
                end
                b = computeSGTRadial(sys; family=:force, rs_km=R, kw...)
                e = relL2(radialToDisk(x["rsgt"], radii, R, R, :force, θ)[1], radialToDisk(b.rad[1], radii, R, R, :force, θ)[1]); global worst = max(worst, e)
                result("check f=$(round(ω / 2π; digits=4)) Hz, RSGT against direct: $(sci(e))")
            end
            worst < F_("tol", 1e-5) || error("basis check failed: $(worst)")
        end
    end
elseif stage == "probe"
    f = F_("f", 1.0); h = F_("h", 0.5); nl = Int(F_("nl", 20)); dr = F_("dr", 2.0); radii = collect(3480.0:dr:3980.0)
    tb = time(); sys = sgtSystems(modelName, scheme, h; nearRows=nearRows); R = sys.psv.R; tb = time() - tb
    for (fam, rs) in fams(R)
        lc = lcutSourceReceiver(sys.model, snap(f), rs, maximum(radii); ε=ε)
        a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=fill(snap(f), Threads.nthreads()), ωI=ωI, lmaxOf=_ -> nl, verbose=false)
        a = computeSGTRadial(sys; family=fam, rs_km=rs, radii=radii, ωs=fill(snap(f), 2Threads.nthreads()), ωI=ωI, lmaxOf=_ -> 5nl, verbose=false)   # first call = warm-up
        ms = 1e3 * (a.tsolve + a.teval) / a.nsys
        # Σ_ω lcut(ω) over fmin..f, on 20 sampled frequencies
        f1 = F_("fmin", 0.05); fr = range(f1, f; length=20)
        n = sum(lcutSourceReceiver(sys.model, 2π * x, rs, maximum(radii); ε=ε) + 1 for x in fr) / 20 * (f - f1) * tlen
        result("$(fam) f=$(f) Hz h=$(h): lcut=$(lc), systems $(round(tb; digits=1)) s, n(P-SV)=$(a.nP), $(round(ms; digits=2)) ms per (ω,l) (all $(Threads.nthreads()) threads busy, $(length(radii)) radii) " *
               "-> band $(f1)-$(f) Hz: $(sci(n)) (ω,l), $(round(n * ms / 3.6e6; digits=1)) core-hours, $(round(n * 20 * length(radii) * 8 / 1e9; digits=0)) GB, peak memory $(round(Sys.maxrss() / 2^30; digits=1)) GB")
    end
else
    error("unknown stage $(stage)")
end
result("done in $(round(time() - t0; digits=1)) s")
