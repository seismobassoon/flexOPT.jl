# cc_event.jl — first-version data vs synthetic cross-correlation for ONE event.
# Pure Julia stdlib (no packages needed). Reads SAC binary, pairs traces by
# header (network.station.component-last-letter), filters, windows, cross-correlates.
# Writes ONLY the output CSV you name (default ./cc_<event>.csv). Never touches inputs.
#
# Usage on stella:
#   julia cc_event.jl DATA_EVENT_DIR SYNTH_EVENT_DIR [options]
# Options (all optional):
#   --out file.csv        output table
#   --comp T              component letter to use (T, R, Z ...; default T for SH)
#   --fmin 0.01 --fmax 0.0333   bandpass in Hz (default 30-100 s)
#   --tref t1             SAC header to centre the window on (a, t0..t9). If absent
#                         or unset (-12345), window centres on the synthetic's peak.
#   --pre 40 --post 60    window around tref (s)
#   --maxlag 15           max |lag| searched (s)
#   --stf file.sac        convolve the synthetic with this STF (e.g. SCARDEC avg)
#
# ASSUMPTIONS (please check, marked A1..A5):
#  A1 data and synthetics are SAC binary (either endianness), evenly sampled.
#  A2 times are taken relative to the origin: B - O, or B if O is unset (reference = origin).
#  A3 pairing key = KNETWK.KSTNM + last char of KCMPNM (filename used if KCMPNM unset).
#  A4 data are already instrument-corrected to the same quantity as the synthetics
#     (otherwise CC is fine but the amplitude ratio is meaningless).
#  A5 synthetics are NOT already convolved with an STF (use --stf if needed).
# Sign convention: lag > 0  =>  data arrive LATER than synthetic (slow anomaly).

using Printf, Dates

# ---------------- SAC reader ----------------
struct Sac
    delta::Float64; b::Float64; t0abs::DateTime
    hdrf::Vector{Float32}; net::String; sta::String; cmp::String
    gcarc::Float64; az::Float64; baz::Float64; evdp::Float64
    x::Vector{Float64}; path::String
end
const FIDX = Dict("delta"=>0,"b"=>5,"e"=>6,"o"=>7,"a"=>8,
    (["t$i"=>10+i for i in 0:9])..., "gcarc"=>53,"az"=>51,"baz"=>52,"evdp"=>38)
kstr(b, off, n) = strip(replace(String(b[off+1:off+n]), '\0'=>' '))

function readsac(path)
    raw = read(path)
    length(raw) < 632 && error("too short for SAC: $path")
    ints = reinterpret(Int32, raw[281:440])
    swap = ints[7] != 6
    swap && bswap.(ints)[7] != 6 && error("NVHDR!=6, not SAC? $path")
    fl = reinterpret(Float32, raw[1:280]); fl = swap ? bswap.(fl) : collect(fl)
    iv = swap ? bswap.(ints) : collect(ints)
    npts = iv[10]
    d = reinterpret(Float32, raw[633:632+4npts]); d = swap ? bswap.(d) : d
    ch = raw[441:632]
    yr, jd, hh, mi, ss, ms = iv[1:6]
    ref = yr < 0 ? DateTime(1970) : DateTime(yr) + Day(jd-1) + Hour(hh) + Minute(mi) + Second(ss) + Millisecond(ms)
    cmp = kstr(ch,160,8)
    (isempty(cmp) || cmp == "-12345") && (cmp = split(basename(path), '.')[end])
    Sac(fl[1], fl[6], ref, fl, kstr(ch,168,8), kstr(ch,0,8), cmp,
        fl[54], fl[52], fl[53], fl[39], Float64.(d), path)
end
hdr(s::Sac, k) = Float64(s.hdrf[FIDX[k]+1])
# All times are relative to the event ORIGIN (A2): t = header time - O, and when O is
# unset the SAC reference time is taken as the origin.  (The AxiSEM synthetics have
# B = O = 0 and no NZ* reference, so absolute times cannot be used.)
oref(s::Sac) = (o = hdr(s, "o"); o == -12345 ? 0.0 : o)
tstart(s::Sac) = s.b - oref(s)
tabs(s::Sac, k) = (v = hdr(s,k); v == -12345 ? NaN : v - oref(s))

# ---------------- signal tools ----------------
# RBJ biquad (lowpass/highpass) with quality factor Q
function biquad(kind, fc, dt, Q)
    w = 2π*fc*dt; c = cos(w); α = sin(w)/(2Q)
    b = kind == :lp ? [(1-c)/2, 1-c, (1-c)/2] : [(1+c)/2, -(1+c), (1+c)/2]
    a = [1+α, -2c, 1-α]
    b ./ a[1], a ./ a[1]
end
function filt1(b, a, x)
    y = similar(x); x1=x2=y1=y2=0.0
    @inbounds for i in eachindex(x)
        yi = b[1]*x[i]+b[2]*x1+b[3]*x2-a[2]*y1-a[3]*y2
        x2=x1; x1=x[i]; y2=y1; y1=yi; y[i]=yi
    end; y
end
# 4th-order Butterworth band-pass (2 HP + 2 LP biquads), zero-phase (fwd+bwd)
function bandpass(x, dt, fmin, fmax)
    y = x .- sum(x)/length(x)
    n = length(y); tap = max(1, n ÷ 20)        # 5% cosine taper
    for i in 1:tap; w = 0.5(1-cos(π*(i-1)/tap)); y[i]*=w; y[n-i+1]*=w; end
    for Q in (0.5412, 1.3066), (kind,fc) in ((:hp,fmin),(:lp,fmax))
        b,a = biquad(kind, fc, dt, Q)
        y = reverse(filt1(b,a,reverse(filt1(b,a,y))))
    end; y
end
# linear interpolation of trace s (filtered samples y) at absolute times t
function interp(y, t1, dt, t)
    out = zeros(length(t))
    for (k,tk) in enumerate(t)
        u = (tk-t1)/dt; i = floor(Int,u); f = u-i
        (i >= 0 && i+2 <= length(y)) && (out[k] = (1-f)*y[i+1] + f*y[i+2])
    end; out
end
function convolve(x, stf)
    n = length(x); y = zeros(n)
    for i in 1:n, j in 1:min(i,length(stf)); y[i] += x[i-j+1]*stf[j]; end; y
end

# ---------------- main ----------------
function parseargs(a)
    o = Dict{String,String}("comp"=>"T","fmin"=>"0.01","fmax"=>"0.0333",
        "pre"=>"40","post"=>"60","maxlag"=>"15","tref"=>"")
    pos = String[]; i = 1
    while i <= length(a)
        if startswith(a[i],"--"); o[a[i][3:end]] = a[i+1]; i += 2
        else push!(pos,a[i]); i += 1; end
    end; pos, o
end
# Network/station/component from the file name when it looks like
#   data:   STA.NET.CHAN.LOC.EVENT   (AAM.US.BHT.00.20211009_1058)
#   synth:  STA.NET.comp             (AAM.US.t)
# otherwise from the SAC header.  Several location codes: keep "00", else the first.
function fileinfo(path, s)
    t = split(basename(path), '.')
    if length(t) >= 3 && !isempty(t[3])
        loc = length(t) >= 5 ? String(t[4]) : ""
        return String(t[1]), String(t[2]), String(t[3]), loc
    end
    return s.sta, s.net, s.cmp, ""
end
function loaddir(dir, comp)
    D = Dict{String,Sac}(); L = Dict{String,String}()
    for f in readdir(dir; join=true)
        isfile(f) || continue
        s = try readsac(f) catch; continue end
        sta, net, cmp, loc = fileinfo(f, s)
        uppercase(cmp[end:end]) == comp || continue
        k = "$(net).$(sta)"
        if haskey(D, k)
            (L[k] == "00" || (loc != "00" && L[k] <= loc)) && continue
        end
        D[k] = Sac(s.delta, s.b, s.t0abs, s.hdrf, net, sta, cmp, s.gcarc, s.az, s.baz, s.evdp, s.x, s.path)
        L[k] = loc
    end; D
end

# Pair data and synthetics: NET.STA, then STA alone, then case-insensitive STA
# (synthetic headers often carry a dummy or empty network). Prints what it did.
function pairtraces(D, S)
    for (name, f) in (("NET.STA (file name)", x -> "$(x.net).$(x.sta)"), ("STA", x -> x.sta), ("sta (case-insensitive)", x -> uppercase(strip(x.sta))))
        Dk = Dict(f(x) => x for x in values(D)); Sk = Dict(f(x) => x for x in values(S))
        ks = intersect(keys(Dk), keys(Sk))
        if !isempty(ks)
            println("pairing by ", name, ": ", length(ks), " pairs")
            return Dict("$(Dk[k].net).$(Dk[k].sta)" => (Dk[k], Sk[k]) for k in ks)
        end
    end
    println("No pairs. First data / synthetic traces (file | KNETWK | KSTNM | KCMPNM):")
    for (lab, X) in (("data", D), ("synth", S)), x in first(collect(values(X)), 4)
        println("  ", lab, "  ", basename(x.path), " | '", x.net, "' | '", x.sta, "' | '", x.cmp, "'")
    end
    return Dict{String,Tuple{Sac,Sac}}()
end

"Event name from a data folder: the folder itself, or its parent for .../<event>/raw_bb."
eventname(dir) = (d = rstrip(normpath(dir), '/'); b = basename(d); occursin(r"^\d{8}_\d{4}", b) ? b : basename(dirname(d)))

function main(args)
    pos, o = parseargs(args)
    length(pos) == 2 || (println("usage: julia cc_event.jl DATA_DIR SYNTH_DIR [opts]"); return)
    comp = uppercase(o["comp"]); fmin=parse(Float64,o["fmin"]); fmax=parse(Float64,o["fmax"])
    pre=parse(Float64,o["pre"]); post=parse(Float64,o["post"]); maxlag=parse(Float64,o["maxlag"])
    D = loaddir(pos[1], comp); S = loaddir(pos[2], comp)
    @printf("data %d traces, synth %d traces, comp %s\n", length(D), length(S), comp)
    P = pairtraces(D, S); keys_ = sort(collect(keys(P)))
    isempty(keys_) && return
    stf = haskey(o,"stf") ? readsac(o["stf"]) : nothing
    out = get(o,"out","cc_$(eventname(pos[1]))_$(comp).csv")
    io = open(out,"w")
    println(io,"station,gcarc,az,tref_src,tref_rel_o,cc0,ccmax,lag_s,ampratio,snr_proxy")
    for k in keys_
        d, s = P[k]
        dt = max(d.delta, s.delta)
        sx = s.x
        if stf !== nothing   # resample STF to synth dt, unit area
            g = interp(stf.x, 0.0, stf.delta, 0:s.delta:(length(stf.x)-1)*stf.delta)
            g ./= sum(g); sx = convolve(sx, g)
        end
        yd = bandpass(d.x, d.delta, fmin, fmax); ys = bandpass(sx, s.delta, fmin, fmax)
        # window centre (absolute time)
        src = "synpeak"; tc = NaN
        if !isempty(o["tref"])
            tc = tabs(s, lowercase(o["tref"])); isnan(tc) && (tc = tabs(d, lowercase(o["tref"])))
            isnan(tc) || (src = o["tref"])
        end
        if isnan(tc)
            tc = tstart(s) + (argmax(abs.(ys))-1)*s.delta
        end
        tw = (tc-pre):dt:(tc+post)
        wd = interp(yd, tstart(d), d.delta, tw)
        ws = interp(ys, tstart(s), s.delta, tw)
        nl = round(Int, maxlag/dt); best=-Inf; bl=0; cc0=NaN
        nd = sqrt(sum(abs2,wd))
        for L in -nl:nl
            sh = interp(ys, tstart(s), s.delta, tw .- L*dt)  # s(t - τ)
            c = sum(wd .* sh) / (nd*sqrt(sum(abs2,sh)) + eps())
            L == 0 && (cc0 = c)
            c > best && (best = c; bl = L)
        end
        ssh = interp(ys, tstart(s), s.delta, tw .- bl*dt)
        ar = nd / (sqrt(sum(abs2,ssh)) + eps())
        # crude SNR proxy: window RMS / RMS of the 'pre'-long segment before the window
        noise = interp(yd, tstart(d), d.delta, (tc-pre-2pre):dt:(tc-pre))
        snr = sqrt(sum(abs2,wd)/length(wd)) / (sqrt(sum(abs2,noise)/length(noise)) + eps())
        o_abs = tabs(s,"o"); trel = isnan(o_abs) ? NaN : tc - o_abs
        @printf(io,"%s,%.3f,%.2f,%s,%.2f,%.4f,%.4f,%.2f,%.4g,%.2f\n",
            k, s.gcarc, s.az, src, trel, cc0, best, bl*dt, ar, snr)
    end
    close(io); println("wrote ", out)
end
if abspath(PROGRAM_FILE) == abspath(@__FILE__())
    main(ARGS)
end
