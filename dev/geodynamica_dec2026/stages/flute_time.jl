# dev/geodynamica_dec2026/stages/flute_time.jl -- a played flute in the TIME domain: the resonator computed by
# OPT3 (flute_notes.jl: frequency and Q of the first three resonances of each fingering, pressure in the air,
# tone holes of Boehm's schema) driven by a self-sustained, nonlinear JET-DRIVE model at the embouchure edge.
#
# Why not a full space–time OPT run: famousEquations has 2DacousticTime (scalar wave equation), but at the
# grid that resolves the 0.4 mm wall and the holes (dx = 0.2 mm) the CFL step is ~3e-7 s: 3e6 steps per second
# of sound on 1.5e5 nodes. The jet is a lumped, delayed nonlinear source at one point of the resonator, so
# the standard reduced model is used: OPT gives the linear resonator (modal fit), the time integration
# carries the nonlinearity (as in recorder / flue-pipe synthesis).
#
# Jet-drive model (Verge et al. 1997, JASA 101, 2914; Auvray, Fabre & Lagrée 2012, JASA 131, 1574), symbols
# as there: jet velocity U_j = √(2 P_m / ρ), convection delay τ = W / (0.4 U_j), transverse jet displacement
# η(t) = (h / U_j) e^{α_i W} v(t − τ) with α_i = 0.4 / h, source pressure
#     Δp_src = (ρ δ_d b U_j / W) d/dt tanh((η − y0) / b),   δ_d = (4/π) √(2 h W),  b = 2h/5,
# vortex-shedding loss Δp_los = −(ρ/2) (v / 0.6)² sign v. Resonator (acoustic velocity v in the window):
#     v̈_m + (ω_m / Q_m) v̇_m + ω_m² v_m = a_m d/dt (Δp_src + Δp_los),  v = Σ v_m,
# a_m = 2 S_p / (ρ L_eff S_w), L_eff = c / (2 f_1) (open–open pipe modal weight), m = 1…3 from OPT.
# Flute numbers (illustrative): lip opening h = 1 mm, lip–edge distance W = 7 mm, window S_w = 10 × 12 mm²,
# bore S_p = π (9.5 mm)², offset y0 = 0.1 h; the player sets the jet so that f_1 τ = 0.4 (jet speed grows
# with pitch, as flutists do -- Fletcher & Rossing 1998, ch. 16). Output: radiated sound ∝ d(S_w v)/dt.
# Sign and delay chosen from a scan on C4 (scratch jet_scan.jl, 18 Dec): with sgn = −1 the regimes follow the
# blowing pressure as in real flue instruments -- fundamental for f1 τ ≈ 0.65–0.78, octave (2nd mode) for
# 0.3–0.45, twelfth (3rd mode) for 0.18–0.28; ftau = 0.72 plays the fundamental, ftauOver = 0.375 the
# overblown octave of C4 (one extra sound file). Bug found on the way: `2f1` is the Float32 literal 20.0 in
# Julia, not 2 × f1 (L_eff was 17 m and nothing oscillated).
@isdefined(notesResult) || include(joinpath(@__DIR__, "flute_notes.jl"))
# v3 (19 Dec): by default the notes are played on the TUNED resonator of flute_tune.jl (chimneys calibrated to
# equal temperament, A4 = 440 Hz); GEO_FLUTE_TUNED=0 plays the untuned flute_notes resonator as in v2.
FLUTE_TUNED = get(ENV, "GEO_FLUTE_TUNED", "1") == "1"
FLUTE_TUNED && !@isdefined(tunedResult) && include(joinpath(@__DIR__, "flute_tune.jl"))
fluteModes(nm) = FLUTE_TUNED ? tunedResult[nm] : notesResult[nm]
@isdefined(sonification) || include(joinpath(@__DIR__, "..", "..", "..", "src", "sonification.jl")); using .sonification
JET = (h=1e-3, W=7e-3, Sw=10e-3 * 12e-3, y0=0.1, ftau=0.72, ftauOver=0.375, sgn=-1.0, ρ=1.2, c=343.0, fs=8 * 44100, T=1.2, attack=0.06, release=0.08)

function playNote(modes, J; ftau=J.ftau)
    f1 = modes[1][1]; ρ = J.ρ; h, W = J.h, J.W
    Uj = W * f1 / (0.4 * ftau)                    # f1 τ = ftau
    τ = W / (0.4 * Uj); b = 2h / 5; αi = 0.4 / h; δd = (4 / π) * sqrt(2h * W)
    Sp = π * 9.5e-3^2; Leff = J.c / (2 * f1); a = 2Sp / (ρ * Leff * J.Sw)
    dt = 1 / J.fs; nT = round(Int, J.T * J.fs); nd = max(1, round(Int, τ / dt))
    ωm = [2π * m[1] for m in modes]; Qm = [m[2] for m in modes]
    v = zeros(length(modes)); w = zeros(length(modes))   # w = dv_m/dt
    vh = zeros(nT); out = zeros(nT); Pprev = 0.0; Tprev = 0.0; vtot = 0.0
    for n in 1:nT
        t = n * dt
        env = min(t / J.attack, 1.0) * (t > J.T - J.release ? max((J.T - t) / J.release, 0.0) : 1.0)
        U = Uj * sqrt(env + 1e-6)
        vd = n > nd ? vh[n-nd] : 0.0
        η = (h / Uj) * exp(αi * W) * vd + 1e-9 * randn()        # tiny noise starts the oscillation
        Tn = tanh((η - J.y0 * h) / b); dT = n == 1 ? 0.0 : (Tn - Tprev) / dt; Tprev = Tn   # Δp_src ∝ d/dt tanh
        P = J.sgn * (ρ * δd * b * U / W) * dT - (ρ / 2) * (vtot / 0.6)^2 * sign(vtot)
        dP = (P - Pprev) / dt; Pprev = P
        for m in eachindex(v)                                   # semi-implicit (symplectic) Euler
            w[m] += dt * (a * dP - (ωm[m] / Qm[m]) * w[m] - ωm[m]^2 * v[m]); v[m] += dt * w[m]
        end
        vnew = sum(v); out[n] = J.Sw * (vnew - vtot) / dt; vtot = vnew; vh[n] = vtot
    end
    # decimate to 44.1 kHz (box filter of 8 samples)
    k = J.fs ÷ 44100; y = [sum(out[(i-1)*k+1:i*k]) / k for i in 1:nT÷k]
    (; y, dt44=k * dt, Uj, Pm=ρ * Uj^2 / 2, τ)
end

timeParams = Dict{String,Any}("stage" => "flutetime", "codeVersion" => CODE_VERSION["flutetime"], "jet" => JET, "notes" => NOTES, "tuned" => FLUTE_TUNED, "tune" => (FLUTE_TUNED ? TUNE : nothing))
devRedo!("flutetime", timeParams, GEO_CACHE_DIR, "flutetime")
timeResult = myProduceOrLoad(timeParams, GEO_CACHE_DIR, "flutetime") do cfg
    out = Dict{String,Any}()
    for nm in NOTES.names
        r = playNote(fluteModes(nm)["modes"], JET)
        y = r.y; ss = y[end÷2:end-round(Int, 0.15 / r.dt44)]
        # sounding frequency: zero crossings of the steady part
        zc = [i for i in 2:length(ss) if ss[i-1] < 0 <= ss[i]]
        fpl = length(zc) > 2 ? (length(zc) - 1) / ((zc[end] - zc[1]) * r.dt44) : NaN
        @printf("  %-3s: P_m %4.0f Pa (U_j %4.1f m/s), sounding %7.2f Hz (resonance f1 %7.2f Hz), rms %.2e\n",
            nm, r.Pm, r.Uj, fpl, fluteModes(nm)["fpk"], sqrt(sum(abs2, ss) / max(length(ss), 1)))
        out[nm] = Dict("y" => y, "dt" => r.dt44, "Pm" => r.Pm, "fplay" => fpl)
    end
    let r = playNote(fluteModes("C4")["modes"], JET; ftau=JET.ftauOver)
        ss = r.y[end÷2:end-round(Int, 0.15 / r.dt44)]; zc = [i for i in 2:length(ss) if ss[i-1] < 0 <= ss[i]]
        fpl = (length(zc) - 1) / ((zc[end] - zc[1]) * r.dt44)
        @printf("  C4 fingering, blown harder (P_m %4.0f Pa): sounding %7.2f Hz (2nd resonance %7.2f Hz)\n", r.Pm, fpl, fluteModes("C4")["modes"][2][1])
        out["C4over"] = Dict("y" => r.y, "dt" => r.dt44, "Pm" => r.Pm, "fplay" => fpl)
    end
    out
end

let wdir = joinpath(DEV_OUTPUT_DIR[], "sounds"); mkpath(wdir)
    rs = [sonify_signal(timeResult[nm]["y"], timeResult[nm]["dt"]; acceleration=1.0) for nm in NOTES.names]
    for (nm, r) in zip(NOTES.names, rs)
        write_sonification(joinpath(wdir, "flute_note_$(nm).wav"), r)
    end
    write_sonification(joinpath(wdir, "flute_scale_C4_C5.wav"), concatenate_audio(rs...; gap_seconds=0.15))
    write_sonification(joinpath(wdir, "flute_C4_then_overblown.wav"), concatenate_audio(rs[1],
        sonify_signal(timeResult["C4over"]["y"], timeResult["C4over"]["dt"]; acceleration=1.0); gap_seconds=0.2))
    println("  sounds: ", wdir)
end

let N = NOTES, fig = Figure(size=(1300, 950), fontsize=13)
    ax1 = Axis(fig[1, 1], xticks=(1:length(N.names), N.names), ylabel="cents from equal temperament (A4 = 440 Hz)",
        title="(a) first resonance per fingering")
    etf(q) = 440.0 * 2.0^((N.n[q] - 9) / 12)
    for (ch, col, lab) in ((false, :gray70, "slot holes, no chimney"), (true, :gray40, "slot holes + equivalent chimney"))
        R = fluteNotes(merge(N, (chimney=ch,)))
        cm = [1200log2(R[nm]["fpk"] / etf(q)) for (q, nm) in enumerate(N.names)]
        scatterlines!(ax1, 1:length(cm), cm, color=col, label=@sprintf("%s (C4 %.0f Hz)", lab, R["C4"]["fpk"]))
    end
    if @isdefined(tunedResult)
        cm = [1200log2(tunedResult[nm]["fpk"] / etf(q)) for (q, nm) in enumerate(N.names)]
        scatterlines!(ax1, 1:length(cm), cm, color=:crimson, label=@sprintf("tuned: embouchure chimney + hole positions (C4 %.1f Hz)", tunedResult["C4"]["fpk"]))
        fp = [1200log2(timeResult[nm]["fplay"] / etf(q)) for (q, nm) in enumerate(N.names)]
        FLUTE_TUNED && scatter!(ax1, 1:length(fp), fp, color=:crimson, marker=:xcross, markersize=12, label="tuned, played (jet model)")
    end
    hspan!(ax1, -10, 10, color=(:crimson, 0.08)); hlines!(ax1, [0.0], color=:black, linestyle=:dot)
    axislegend(ax1, position=:lt, framevisible=false, labelsize=11)
    ax2 = Axis(fig[1, 2], xlabel="time (ms)", yticks=(1:length(N.names), N.names),
        title="(b) played notes (jet-drive model), 20 ms of steady sound")
    for (q, nm) in enumerate(N.names)
        y = timeResult[nm]["y"]; dt = timeResult[nm]["dt"]; i0 = round(Int, 0.6 / dt); ni = round(Int, 0.02 / dt)
        seg = y[i0:i0+ni]; lines!(ax2, (0:ni) .* dt .* 1e3, q .+ 0.4 .* seg ./ maximum(abs, y), color=:black)
    end
    ax3 = Axis(fig[2, 1:2], xlabel="frequency (Hz)", ylabel="|P| (dB, rel. max)", title="(c) spectra of the played notes (steady part)")
    for (q, nm) in enumerate(N.names)
        y = timeResult[nm]["y"]; dt = timeResult[nm]["dt"]; i0 = round(Int, 0.6 / dt); seg = y[i0:i0+round(Int, 0.4 / dt)]
        seg = seg .* (0.5 .- 0.5cos.(2π .* (0:length(seg)-1) ./ (length(seg) - 1)))
        fr = 50.0:2.0:3000.0; nn = 0:length(seg)-1
        P = [abs(sum(seg .* cis.(-2π * f * dt .* nn))) for f in fr]
        lines!(ax3, fr, 20log10.(P ./ maximum(P) .+ 1e-6), label=nm)
    end
    axislegend(ax3, position=:rt, nbanks=2, framevisible=false, labelsize=11); ylims!(ax3, -80, 5)
    Label(fig[0, 1:2], "Flute with tone holes (Boehm's schema), OPT3 u + P resonator (2-D, rigid wall) + jet-drive model (Verge et al. 1997; Auvray et al. 2012)", fontsize=12)
    geoSave(fig, "flute_notes")
end
