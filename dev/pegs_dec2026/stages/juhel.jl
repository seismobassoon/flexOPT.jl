# dev/pegs_dec2026/stages/juhel.jl -- Tohoku PEGS in the configuration of Juhel et al. (2019, GJI 216, 935,
# "Normal mode simulation of prompt elastogravity signals induced by an earthquake rupture"), to check that the
# frequency-domain, degree-by-degree solution of lib/selfGravSphere.jl reproduces their normal-mode sums:
#   isotropic PREM WITHOUT ocean (original PREM crust, no 40 km continental crust), spherical, self-gravitating,
#   hydrostatic prestress, no rotation / ellipticity; GCMT source and triangular moment rate as in tohoku.jl;
#   their mode sum: l ≤ 2695, f ≤ 200 mHz with a taper from 100 to 200 mHz -> here lmax = 2695 at every
#   frequency (constant: see tohoku.jl v3), spectra to 0.2 Hz, cosine taper from 0.1 to 0.2 Hz;
#   causal Butterworth 2 mHz (2 poles) – 30 mHz (6 poles); stations INU, MDJ (their Figs 7 and 2), KA (GGP
#   site at Kamioka, their full-space check), plus the 11 stations of Vallée et al. (2017).
# Figure top row in their convention (Figs 4, 7: g1 up, −s̈, and g1 − s̈, truncated at P).
# Outputs per station: g1 (vertical gravity perturbation, positive up as δg_up here), induced ground acceleration
# ü (relative to the elastic run), a_z = ü − δg_up; full SNREI and first-order variants.
# The same numerics are also run with PREM + 40 km continental crust (tohoku.jl's model) to separate the model
# effect from the numerics (variants full / none only).
include(joinpath(@__DIR__, "..", "lib", "selfGravSphere.jl"))
"Epicentral distance (°) and azimuth (° from N) on the sphere (geographic latitudes), as in tohoku.jl."
function juhDistAz(la0, lo0, la, lo)
    a, b, c, d = deg2rad.((la0, lo0, la, lo))
    Δ = acos(clamp(sin(a) * sin(c) + cos(a) * cos(c) * cos(d - b), -1, 1))
    az = atan(sin(d - b) * cos(c), cos(a) * sin(c) - sin(a) * cos(c) * cos(d - b))
    rad2deg(Δ), mod(rad2deg(az), 360)
end

JUH = (lat=37.52, lon=143.05, depth=20e3, sdr=(203.0, 10.0, 88.0), M0=5.31e22, τ=70.0,
    tlen=parse(Float64, get(ENV, "PEGS_JUH_TLEN", "2048")), fmax=parse(Float64, get(ENV, "PEGS_JUH_FMAX", "0.2")),
    taperFrom=0.5, omegaiTlen=1e-10, nchunk=10, band=(fh=0.002, nh=2, fl=0.03, nl=6),
    grid=(crust=2e3, top=3e3, mid=10e3, core=20e3), lmax=parse(Int, get(ENV, "PEGS_JUH_LMAX", "2695")),
    stations=[("KA", 36.43, 137.308), ("MAJO", 36.54567, 138.20406), ("INU", 35.35, 137.029), ("SHR", 44.0569, 144.9898),
        ("MDJ", 44.61763, 129.59341), ("FUK", 32.7137, 128.7586), ("INCN", 37.4776, 126.6239),
        ("NE93", 46.926998, 122.430199), ("BJT", 40.019074, 116.171611), ("MA2", 59.5756, 150.77),
        ("XAN", 34.03107, 108.92321), ("ULN", 47.8651, 107.0532)])
juhDA = [juhDistAz(JUH.lat, JUH.lon, s[2], s[3]) for s in JUH.stations]

function juhRun(model)
    zones = model == :prem ? premIso(crust=:prem, ocean=false) : premIso(crust=:continental40)
    S = sgSystem(zones; h=r -> r > 6000e3 ? JUH.grid.crust : r > 5700e3 ? JUH.grid.top : (r > 3480e3 ? JUH.grid.mid : JUH.grid.core))
    rs = S.a - JUH.depth
    @printf("  %s: %d dofs; g(a) = %.4f m/s², ρ(a) = %.0f\n", model, S.nd, S.gsurf, S.ρsurf)
    # spectra in JUH.nchunk interleaved chunks of frequencies, each cached (a run of 1.5 h was lost on 19 Dec to a
    # segfault of Julia's parallel GC): the sum of the chunks is the full spectrum
    nω = floor(Int, JUH.fmax * JUH.tlen) + 1
    sp = nothing
    for c in 1:JUH.nchunk
        spc = myProduceOrLoad(Dict{String,Any}("stage" => "juhel", "codeVersion" => CODE_VERSION["juhel"], "juh" => JUH,
                "model" => String(model), "chunk" => c), GEO_CACHE_DIR, "juhel_chunk") do cfg
            M = mtFromSDR(JUH.sdr..., JUH.M0)
            t = @elapsed s = pegsSpectra(S, rs, M; Δdeg=first.(juhDA), azdeg=last.(juhDA), tlen=JUH.tlen, fmax=JUH.fmax,
                omegaiTlen=JUH.omegaiTlen, lcap=JUH.lmax, lmaxOf=ω -> JUH.lmax, ωsel=c:JUH.nchunk:nω,
                variants=model == :prem ? (:full, :none, :first) : (:full, :none))
            @printf("  spectra (%s), chunk %d/%d: %.0f s\n", model, c, JUH.nchunk, t); flush(stdout)
            Dict("sp" => s)
        end["sp"]
        if sp === nothing
            sp = spc
        else
            for v in keys(sp.out)
                sp.out[v].U .+= spc.out[v].U; sp.out[v].P .+= spc.out[v].P
            end
        end
    end
    (S=S, sp=sp, tp=firstP(zones, rs, first.(juhDA)))
end
juhModels = Symbol.(split(get(ENV, "PEGS_JUH_MODELS", "prem,continental40"), ","))   # "prem" alone: quick look
juhR = Dict(m => juhRun(m) for m in juhModels)
juhC = haskey(juhR, :continental40)

juhFilt(ωc) = butterworth(im * ωc; JUH.band...) * stfMoment(ωc; τ=JUH.τ)
juhTS(R, X, deriv) = sgTimeSeries(R.sp, X; fac=ωc -> (deriv ? -(ωc^2) : 1.0) * juhFilt(ωc), dt=1.0, tmax=600.0, taperFrom=JUH.taperFrom)
juhTr = Dict{String,Matrix{Float64}}()
let
    for (m, R) in juhR, v in (m == :prem ? (:full, :first) : (:full,))
        O = R.sp.out
        tt, ü = juhTS(R, O[v].U .- O[:none].U, true)
        _, δg = juhTS(R, O[v].P, false)
        _, fa = juhTS(R, (2 * R.S.gsurf / R.S.a) .* (O[v].U .- O[:none].U), false)
        juhTr["udd_$(m)_$v"] = 1e9 .* ü
        juhTr["dg_$(m)_$v"] = 1e9 .* (δg .+ fa)                    # δg_up at the moving sensor (with free air)
        juhTr["a_$(m)_$v"] = juhTr["udd_$(m)_$v"] .- juhTr["dg_$(m)_$v"]
        juhTr["t"] = reshape(tt, :, 1)
    end
    _, üN = juhTS(juhR[:prem], juhR[:prem].sp.out[:none].U, true)
    juhTr["leak"] = 1e9 .* üN
end

println("  Juhel et al. (2019) configuration: PREM (no ocean), lmax $(JUH.lmax), f ≤ $(JUH.fmax) Hz (taper from $(JUH.taperFrom*JUH.fmax) Hz), 5 s before P (nm/s²):")
println("  station   Δ (°)  T_P  |  g1 (δg_up)   ü induced    a_z full |  a_z first | a_z PREM+crust40 | crust effect (own P−5, same t) | leak ≤P−10 s, ≤P−5 s, ≤P")
for (ir, s) in enumerate(JUH.stations)
    tp = juhR[:prem].tp[ir]; i5 = round(Int, tp - 5) + 1; w = 1:round(Int, tp)
    g = juhTr["dg_prem_full"][i5, ir]; u = juhTr["udd_prem_full"][i5, ir]; a = juhTr["a_prem_full"][i5, ir]
    af = juhTr["a_prem_first"][i5, ir]
    tc, ac = juhC ? (juhR[:continental40].tp[ir], juhTr["a_continental40_full"][round(Int, juhR[:continental40].tp[ir] - 5) + 1, ir]) : (NaN, NaN)
    acP = juhC ? juhTr["a_continental40_full"][i5, ir] : NaN       # crust model at PREM's P − 5 s (same time)
    @printf("  %-5s %6.2f %6.1f | %9.3f  %9.3f  %9.3f | %9.3f | %9.3f (P %5.1f s; %7.3f at PREM's P−5) | %+6.1f %% %+6.1f %% | %.1e %.1e %.1e\n", s[1], juhDA[ir][1], tp,
        g, u, a, af, ac, tc, acP, 100 * (ac - a) / abs(a), 100 * (acP - a) / abs(a), maximum(abs.(juhTr["leak"][1:round(Int, tp - 10), ir])), maximum(abs.(juhTr["leak"][1:i5, ir])), maximum(abs.(juhTr["leak"][w, ir])))
end

let fig = Figure(size=(1400, 900)), tt = vec(juhTr["t"])
    for (col, name) in enumerate(("MDJ", "INU", "KA"))
        ir = findfirst(s -> s[1] == name, JUH.stations); tp = juhR[:prem].tp[ir]; w = 1:round(Int, tp) + 1
        ax1 = Axis(fig[1, col], title=@sprintf("%s  Δ = %.1f°, P at %.0f s (PREM)", name, juhDA[ir][1], tp), ylabel="nm/s²")
        # as their Figs 4 and 7: g1 (upward, red), −s̈ (green), sum g1 − s̈ (black) = −a_z
        lines!(ax1, tt[w], juhTr["dg_prem_full"][w, ir], color=:red, linewidth=2, label="g1 (up)")
        lines!(ax1, tt[w], -juhTr["udd_prem_full"][w, ir], color=:green, linewidth=2, label="−s̈ (induced)")
        lines!(ax1, tt[w], -juhTr["a_prem_full"][w, ir], color=:black, linewidth=2, label="g1 − s̈ = −a_z")
        vlines!(ax1, [tp], color=:gray, linestyle=:dash)
        col == 1 && axislegend(ax1, position=:lb, framevisible=false, labelsize=11)
        ax2 = Axis(fig[2, col], title="a_z: full / first order / PREM + 40 km crust", xlabel="time after origin (s)", ylabel="nm/s²")
        w2 = 1:round(Int, tp) + 1
        lines!(ax2, tt[w2], juhTr["a_prem_full"][w2, ir], color=:black, linewidth=2, label="full, PREM")
        lines!(ax2, tt[w2], juhTr["a_prem_first"][w2, ir], color=:crimson, linestyle=:dash, linewidth=2, label="first order, PREM")
        juhC && lines!(ax2, tt[w2], juhTr["a_continental40_full"][w2, ir], color=:dodgerblue, linestyle=:dot, linewidth=2, label="full, PREM + crust 40 km")
        col == 1 && axislegend(ax2, position=:lb, framevisible=false, labelsize=11)
    end
    Label(fig[0, :], "Tohoku 2011 PEGS, configuration of Juhel et al. (2019): PREM without ocean, l ≤ $(JUH.lmax), f ≤ $(JUH.fmax) Hz, 2–30 mHz causal", fontsize=16)
    geoSave(fig, "pegs_juhel_compare")
end
