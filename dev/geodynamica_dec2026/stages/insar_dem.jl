# dev/geodynamica_dec2026/stages/insar_dem.jl -- synthetic interferogram on a real DEM (Asama), multilooking
#
# Deformation: analytic Mogi LOS (stages/insar.jl: the OPT3 half-space run is not right yet, see
# README), source under the summit, flat-Earth formula (topography ignored for the deformation). Added on top (all in LOS range change, C-band λ = INSAR.λradar):
#   * stratified troposphere  κ (h − h̄),  κ = DEM_INSAR.κ (m per m of height)
#   * a smooth turbulent delay (Gaussian-filtered white noise, rms DEM_INSAR.turb)
#   * decorrelation: two circular-Gaussian SLCs with true coherence γ(x) (γ high, lower on
#     steep slopes as a layover / vegetation proxy):
#       s1 = n1,  s2 = e^{-iφ} (γ n1 + √(1−γ²) n2),  interferogram s1 s2*  = phase φ + noise
#   * complex multilooking L × L:  I_L = Σ s1 s2*,  γ̂ = |Σ s1 s2*| / √(Σ|s1|² Σ|s2|²)
# One figure: DEM, noise-free phase, wrapped phase 1×1 / 4×4 / 8×8 looks, true γ, estimated γ̂.
# Not cached (seconds). DEM: GMT @earth_relief_03s (local tile cache).
using Random
!@isdefined(insarResult) && include(joinpath(GEO_STAGES, "insar.jl"))      # cache hit (for mogi, losVector, INSAR)
import GMT

DEM_INSAR = (lon=138.523, lat=36.406, half=0.08, dem="@earth_relief_03s", κ=1e-5, turb=0.004,
    γHigh=0.85, γLow=0.25, slopeLow=25.0, looks=(1, 4, 8), seed=20261217)

let D = DEM_INSAR, S = INSAR, r = insarResult
    G = GMT.grdcut(D.dem, region=(D.lon - D.half / cosd(D.lat), D.lon + D.half / cosd(D.lat), D.lat - D.half, D.lat + D.half))
    lon = collect(Float64.(G.x)); lat = collect(Float64.(G.y)); h = Float64.(G.z)
    length(lon) == size(h, 2) && (h = permutedims(h))          # h[ilon, ilat]
    lon = lon[1:size(h, 1)]; lat = lat[1:size(h, 2)]
    ex = [(l - D.lon) * 111.32e3 * cosd(D.lat) for l in lon]   # metres east / north of the summit
    ny = [(l - D.lat) * 111.32e3 for l in lat]
    nx, nyy = length(ex), length(ny)
    @printf("  DEM %s: %d × %d pixels, %.0f m, h %.0f–%.0f m\n", D.dem, nx, nyy, ex[2] - ex[1], minimum(h), maximum(h))
    ŝ = losVector(S.incidence, S.heading)
    los = [sum(ŝ .* mogi(x, y, S.d, S.ΔV)) for x in ex, y in ny]
    rng = Xoshiro(D.seed)
    gsmooth(A, σpx) = begin
        k = -ceil(Int, 3σpx):ceil(Int, 3σpx); w = exp.(-(k .^ 2) ./ (2σpx^2)); w ./= sum(w)
        B = similar(A)
        for j in axes(A, 2), i in axes(A, 1)
            B[i, j] = sum(w[a] * A[clamp(i + k[a], 1, size(A, 1)), j] for a in eachindex(k))
        end
        C = similar(B)
        for j in axes(A, 2), i in axes(A, 1)
            C[i, j] = sum(w[a] * B[i, clamp(j + k[a], 1, size(A, 2))] for a in eachindex(k))
        end
        C
    end
    turb = gsmooth(randn(rng, nx, nyy), 12.0); turb .*= D.turb / std(turb)
    atmo = D.κ .* (h .- mean(h)) .+ turb
    toPhase(rangeChange) = -4π .* rangeChange ./ S.λradar        # uplift towards the satellite: negative range change
    φdef = toPhase(-los); φatm = toPhase(atmo); φ = φdef .+ φatm
    # true coherence from the slope
    dxm = ex[2] - ex[1]
    slope = [atand(hypot((h[min(i + 1, nx), j] - h[max(i - 1, 1), j]) / (2dxm), (h[i, min(j + 1, nyy)] - h[i, max(j - 1, 1)]) / (2dxm)))
             for i in 1:nx, j in 1:nyy]
    γ = D.γLow .+ (D.γHigh - D.γLow) .* (1 .- clamp.(slope ./ D.slopeLow, 0, 1))
    cg() = (randn(rng, nx, nyy) .+ im .* randn(rng, nx, nyy)) ./ sqrt(2)
    n1, n2 = cg(), cg()
    s1 = n1
    s2 = exp.(-im .* φ) .* (γ .* n1 .+ sqrt.(1 .- γ .^ 2) .* n2)
    ifg = s1 .* conj.(s2)                                       # phase = φ + decorrelation noise
    function multilook(L)
        mx, my = nx ÷ L, nyy ÷ L
        I = [sum(ifg[(i-1)*L+1:i*L, (j-1)*L+1:j*L]) for i in 1:mx, j in 1:my]
        P1 = [sum(abs2, s1[(i-1)*L+1:i*L, (j-1)*L+1:j*L]) for i in 1:mx, j in 1:my]
        P2 = [sum(abs2, s2[(i-1)*L+1:i*L, (j-1)*L+1:j*L]) for i in 1:mx, j in 1:my]
        xc = [mean(ex[(i-1)*L+1:i*L]) for i in 1:mx] ./ 1e3; yc = [mean(ny[(j-1)*L+1:j*L]) for j in 1:my] ./ 1e3
        (x=xc, y=yc, phase=angle.(I), coh=abs.(I) ./ sqrt.(P1 .* P2))
    end
    ml = [multilook(L) for L in D.looks]
    for (L, m) in zip(D.looks, ml)
        @printf("  %d×%d looks: %d × %d pixels, mean coherence %.2f (true mean %.2f)\n", L, L, size(m.phase)..., mean(m.coh), mean(γ))
    end
    wrap(p) = mod.(p .+ π, 2π) .- π
    fig = Figure(size=(1500, 760), fontsize=13)
    exk, nyk = ex ./ 1e3, ny ./ 1e3
    pk = (colormap=:hsv, colorrange=(-π, π))
    axs = [Axis(fig[i, j], aspect=DataAspect(), xlabel=(i == 2 ? "east (km)" : ""), ylabel=(j == 1 ? "north (km)" : "")) for i in 1:2, j in 1:4]
    axs[1, 1].title = "(a) DEM (Asama, $(D.dem[2:end]))"
    hm = heatmap!(axs[1, 1], exk, nyk, h, colormap=:terrain)
    Colorbar(fig[3, 1], hm, vertical=false, label="elevation (m)", flipaxis=false)
    axs[2, 1].title = "(b) noise-free phase: Mogi + troposphere"
    heatmap!(axs[2, 1], exk, nyk, wrap(φ); pk...)
    for (q, (L, m)) in enumerate(zip(D.looks, ml))
        axs[1, q+1].title = "($(Char('b' + q))) wrapped phase, $(L)×$(L) look" * (L == 1 ? "" : "s")
        hp = heatmap!(axs[1, q+1], m.x, m.y, m.phase; pk...)
        q == 3 && Colorbar(fig[1, 5], hp, label="phase (rad)")
    end
    axs[2, 2].title = "(f) true coherence γ (slope proxy)"
    heatmap!(axs[2, 2], exk, nyk, γ, colormap=:grays, colorrange=(0, 1))
    for (q, (L, m)) in enumerate(zip(D.looks[2:end], ml[2:end]))
        axs[2, q+2].title = "($(Char('f' + q))) estimated coherence, $(L)×$(L) looks"
        hc = heatmap!(axs[2, q+2], m.x, m.y, m.coh, colormap=:grays, colorrange=(0, 1))
        q == 2 && Colorbar(fig[2, 5], hc, label="coherence")
    end
    Label(fig[0, 1:5], @sprintf("Synthetic C-band interferogram (λ = %.1f cm): Mogi source %.0f km below the summit, ΔV = %.0e m³; troposphere %.0f mm/km + %.0f mm turbulence; decorrelation from two simulated SLCs",
        100S.λradar, S.d / 1e3, S.ΔV, 1e6D.κ, 1e3D.turb), fontsize=12)
    geoSave(fig, "insar_dem_multilook")
end
