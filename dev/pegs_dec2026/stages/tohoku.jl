# dev/pegs_dec2026/stages/tohoku.jl -- prompt elasto-gravity signals of Tohoku 2011 in a SELF-GRAVITATING
# spherical Earth (lib/selfGravSphere.jl), at the 11 stations of Vallée et al. (2017, Science 358, 1164), with
# their source and processing:
#   GCMT centroid 37.52°N 143.05°E, 20 km, (strike, dip, rake) = (203°, 10°, 88°), M0 = 5.31e22 N·m, moment
#   rate an isosceles triangle of 140 s from the origin time; PREM mantle + 40 km continental crust (no ocean);
#   vertical acceleration a_z = ü_z − δg_up (upward), 2-pole high-pass 0.002 Hz + 6-pole low-pass 0.03 Hz causal
#   Butterworth; window ending at the P arrival.
# Variants (all in the same spherical code, same grid and l-sum):
#   full    — SNREI: self-coupled u, P, all g0 terms; + free-air 2g u_z/a (Vallée neglected it, ~1 %);
#   first   — "à la Vallée": δg from the elastic (non-gravitating) u, then ü1 from the body force −ρ∇P0 only;
#   firstG  — first order with the g0 terms (∇(ρgU) − g r̂∇·(ρu)) in the force too.
# Pre-P, ü of the elastic run is numerical leakage only (dispersion, l and band truncation): every ü is taken
# relative to it (ü_variant − ü_none), as in stages/halfspace.jl; its size is printed.
# v1 (fmax 0.06 Hz, the 6-pole low-pass only 26 dB down there): leakage of ü_none 300–600 nm/s² before P at
# 12–28°, and the g0-term response (which by causality cannot arrive before P: it is local in u) leaked
# 3–7 nm/s² into the pre-P window of `full` and `firstG` -> v2: fmax 0.12 Hz (filter 72 dB down), finer crust; and ω_I·tlen = ln 1e10 (v1: ln 1e4 let
# the late arrivals of the 4096 s period wrap to t = 0 with weight 1e-4: 150 nm/s² of δg at MAJO at t = 0).
# v3: the SAME lmax at every frequency (2000, taper over the last 20 %): an ω-dependent lmax is an acausal
# filter (test at MAJO: δg(t = 0) = −46 / −1.8 / −0.02 nm/s² for lmax 300 + ωa/2.5 km/s, 600 + 2ωa/2.5 km/s,
# constant 150), and the near-source δg needs l ≫ a/depth; fmax 0.08 Hz (filter 51 dB down) to pay for it.
# v4: constant lmax 2000 AND fmax 0.12 Hz (v3 at 0.08 Hz: `first` fine at every station, MAJO −0.70, INU −0.91
# nm/s² 5 s before P, but the leakage of the elastic run 50–280 nm/s² again polluted `full` through the g0 terms).
include(joinpath(@__DIR__, "..", "lib", "selfGravSphere.jl"))

TOH = (lat=37.52, lon=143.05, depth=20e3, sdr=(203.0, 10.0, 88.0), M0=5.31e22, τ=70.0,
    tlen=4096.0, fmax=parse(Float64, get(ENV, "PEGS_TOH_FMAX", "0.12")), omegaiTlen=1e-10, band=(fh=0.002, nh=2, fl=0.03, nl=6),
    grid=(crust=2e3, top=3e3, mid=10e3, core=20e3), lcap=2500, lmax=2000,
    stations=[("MAJO", 36.54567, 138.20406), ("INU", 35.35, 137.029), ("SHR", 44.0569, 144.9898),
        ("MDJ", 44.61763, 129.59341), ("FUK", 32.7137, 128.7586), ("INCN", 37.4776, 126.6239),
        ("NE93", 46.926998, 122.430199), ("BJT", 40.019074, 116.171611), ("MA2", 59.5756, 150.77),
        ("XAN", 34.03107, 108.92321), ("ULN", 47.8651, 107.0532)],
    paperKm=Dict("MAJO" => 427, "INU" => 587, "SHR" => 673, "MDJ" => 1284, "FUK" => 1390, "INCN" => 1398,
        "NE93" => 1897, "BJT" => 2276, "MA2" => 2438, "XAN" => 3041, "ULN" => 3044))
"Epicentral distance (°) and azimuth (° from N) on the sphere (geographic latitudes)."
function distAz(la0, lo0, la, lo)
    a, b, c, d = deg2rad.((la0, lo0, la, lo))
    Δ = acos(clamp(sin(a) * sin(c) + cos(a) * cos(c) * cos(d - b), -1, 1))
    az = atan(sin(d - b) * cos(c), cos(a) * sin(c) - sin(a) * cos(c) * cos(d - b))
    rad2deg(Δ), mod(rad2deg(az), 360)
end
tohDA = [distAz(TOH.lat, TOH.lon, s[2], s[3]) for s in TOH.stations]
tohZones = premIso(crust=:continental40)
tohSys = sgSystem(tohZones; h=r -> r > 6000e3 ? TOH.grid.crust : r > 5700e3 ? TOH.grid.top : (r > 3480e3 ? TOH.grid.mid : TOH.grid.core))
@printf("  grid: %d dofs; g(a) = %.4f m/s², ρ(a) = %.0f\n", tohSys.nd, tohSys.gsurf, tohSys.ρsurf)
tohRs = tohSys.a - TOH.depth
tohTP = firstP(tohZones, tohRs, first.(tohDA))

tohSpec = myProduceOrLoad(Dict{String,Any}("stage" => "tohoku", "codeVersion" => CODE_VERSION["tohoku"], "toh" => TOH),
        GEO_CACHE_DIR, "tohoku_spectra") do cfg
    M = mtFromSDR(TOH.sdr..., TOH.M0)
    t = @elapsed sp = pegsSpectra(tohSys, tohRs, M; Δdeg=first.(tohDA), azdeg=last.(tohDA), tlen=TOH.tlen,
        fmax=TOH.fmax, omegaiTlen=TOH.omegaiTlen, lcap=TOH.lcap, lmaxOf=ω -> TOH.lmax)
    @printf("  spectra: %.0f s\n", t)
    Dict("sp" => sp)
end["sp"]

# ---------------------------------------------------------------- time series (nm/s²), processing as Vallée
tohFilt(ωc) = butterworth(im * ωc; TOH.band...) * stfMoment(ωc; τ=TOH.τ)
acc(X) = sgTimeSeries(tohSpec, X; fac=ωc -> -(ωc^2) * tohFilt(ωc), dt=1.0, tmax=600.0)
grv(X) = sgTimeSeries(tohSpec, X; fac=ωc -> tohFilt(ωc), dt=1.0, tmax=600.0)
O = tohSpec.out
tt, üN = acc(O[:none].U)
tohTr = Dict{String,Matrix{Float64}}()
for v in (:full, :first, :firstG)
    _, ü = acc(O[v].U .- O[:none].U)
    _, δg = grv(O[v].P)
    tohTr["udd_$v"] = 1e9 .* ü; tohTr["dg_$v"] = 1e9 .* δg
    tohTr["a_$v"] = 1e9 .* (ü .- δg)
end
_, fa = grv((2 * tohSys.gsurf / tohSys.a) .* (O[:full].U .- O[:none].U))
tohTr["a_fullFA"] = tohTr["a_full"] .- 1e9 .* fa
println("  station   Δ (°)  km (paper)  az   T_P (s)  | a_z before P (nm/s², value 5 s before P / min over window):")
println("                                             |  full+FA        full           first (Vallée)   firstG     | leak ü_none")
for (ir, s) in enumerate(TOH.stations)
    Δ, az = tohDA[ir]; tp = tohTP[ir]; i5 = round(Int, tp - 5) + 1; w = 1:round(Int, tp)
    f(k) = @sprintf("%6.2f/%6.2f", tohTr[k][i5, ir], minimum(tohTr[k][w, ir]))
    @printf("  %-5s %7.2f %6.0f (%4d) %5.0f %7.1f  | %s  %s  %s  %s | %.1e\n", s[1], Δ, deg2rad(Δ) * 6371, TOH.paperKm[s[1]], az, tp,
        f("a_fullFA"), f("a_full"), f("a_first"), f("a_firstG"), 1e9 * maximum(abs.(üN[w, ir])))
end

let fig = Figure(size=(1300, 1500))
    ord = sortperm(first.(tohDA))
    for (q, ir) in enumerate(ord)
        s = TOH.stations[ir]; tp = tohTP[ir]; w = 1:round(Int, tp) + 1
        ax = Axis(fig[(q-1)÷3+1, (q-1)%3+1], title=@sprintf("%s  Δ = %.1f°, az %.0f°, P at %.0f s", s[1], tohDA[ir]..., tp),
            xlabel="time after origin (s)", ylabel="a_z (nm/s²)")
        lines!(ax, tt[w], tohTr["a_fullFA"][w, ir], color=:black, linewidth=2, label="self-gravitating (full)")
        lines!(ax, tt[w], tohTr["a_first"][w, ir], color=:crimson, linestyle=:dash, linewidth=2, label="first order (as Vallée et al.)")
        lines!(ax, tt[w], tohTr["a_firstG"][w, ir], color=:dodgerblue, linestyle=:dot, linewidth=2, label="first order + g₀ terms")
        lines!(ax, tt[w], -tohTr["dg_full"][w, ir], color=:gray, linewidth=1, label="−δg only (full)")
        q == 1 && axislegend(ax, position=:lb, framevisible=false, labelsize=10)
    end
    Label(fig[0, :], "Tohoku 2011, prompt elasto-gravity signals: self-gravitating spherical PREM (+40 km crust) vs first-order treatment, 0.002–0.03 Hz", fontsize=16)
    geoSave(fig, "pegs_tohoku_sphere")
end
