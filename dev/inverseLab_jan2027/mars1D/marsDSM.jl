# dev/inverseLab_jan2027/mars1D/marsDSM.jl — reference waveforms of the lab's 1-D Mars with flexOPT (Claude-authored, Dec 2026)
#
# The lab's Mars (application/InverseLab/pluto/MarsCore.jl: layers crust / upper mantle / lower mantle / molten layer / core,
# each linear in radius) is turned into a planet1D model (one zone per layer, a + bξ in ξ = r/R), and the synthetics are
# computed with the 1-D spherical solver of dev/spherical1Delastic/lib (DSM-type: radial grid × spherical harmonics,
# P-SV + fluid core in q = P/ω, and SH), OPT3 by default, one sparse LU per (ω, l) — the CLAUDE.md rule for 1-D in the
# frequency domain. The source side is the pole disk of dev/spherical1DelasticKernel/lib (`computeSGTDisk(...; family =
# :moment)`) at the exact source radius and the exact station distances, as the reference of dev/moonRSGT (moonCheck).
# Needs dev/moonRSGT/env.jl loaded first (solver, recipes, geometry, time series). Nothing in src/ is touched.

using Printf

"Planet1D model of a MarsModel (zones bottom → top, isotropic, elastic)."
function marsPlanet1D(m)
    b = bounds(m); R = MARS_R
    zones = NamedTuple[]
    for k in (:core, :molten, :lmantle, :umantle, :crust)          # bottom → top
        t, u = b[k]; t - u < 1e-6 && continue
        fluid = k in (:core, :molten)
        C = zeros(4, 3)
        for (j, key) in enumerate((:vp, :vs, :rho))
            vt, vb = m.L[key === :rho ? k : k][key]                  # [top, bottom]
            fluid && key === :vs && (vt = vb = 0.0)
            s = (vb - vt) / (t - u)                                  # v(r) = vt + s (t − r)
            C[1, j] = vt + s * t; C[2, j] = -s * R                   # in ξ = r/R
        end
        push!(zones, (ξb=u / R, ξt=t / R, C=C, fluid=fluid, layer=k))
    end
    mdl = planet1D.planet1DPSVmodel(length(zones), Float64(R))
    for (iz, z) in enumerate(zones)
        mdl.solid_or_fluid[iz] = z.fluid ? "F" : "S"
        mdl.normalisedBottomRadius[iz] = z.ξb; mdl.normalisedTopRadius[iz] = z.ξt
        mdl.bottomRadius[iz] = z.ξb * R; mdl.topRadius[iz] = z.ξt * R
        mdl.C_Vpv[iz, :] = z.C[:, 1]; mdl.C_Vph[iz, :] = z.C[:, 1]
        mdl.C_Vsv[iz, :] = z.C[:, 2]; mdl.C_Vsh[iz, :] = z.C[:, 2]
        mdl.C_ρ[iz, :] = z.C[:, 3]; mdl.C_η[iz, :] = [1.0, 0.0, 0.0, 0.0]
        for f in (:C_Qκ, :C_Qμ, :C_QκPower, :C_QμPower)
            getfield(mdl, f)[iz, :] .= 0.0
        end
    end
    mdl.averagedPlanetCMBInKilometer = m.rc + max(m.hm, 0)               # top of the fluid
    mdl.normalisedCMB = mdl.averagedPlanetCMBInKilometer / R
    return mdl
end

"Default parameters: OPT3, h = 10 km, f ≤ 1/30 Hz, tlen 3276.8 s (windows up to ~2000 s without wrap-around) (our pick for the lab: T ≥ 30 s, a few minutes per event)."
marsDSMParams(; kw...) = merge(Dict{String,Any}("scheme" => "OPT3", "h" => 10.0, "fmax" => 1 / 30, "tlen" => 3276.8,
    "omegaiTlen" => 1e-2, "lSlowness" => 2.0, "lExtra" => 60), Dict{String,Any}(string(k) => v for (k, v) in kw))

"""
    marsSystems(m, params; recipes, configs) -> (mdl, psv, sh)

planet1D model and the P-SV (whole planet, fluid core) and SH (solid mantle and crust) systems.
"""
function marsSystems(m, params; recipes, configs)
    mdl = marsPlanet1D(m)
    psv, sh = moonSystems(mdl, params; recipes=recipes, configs=configs)
    return mdl, psv, sh
end

const INSIGHT = (4.5024, 135.6234)                                      # lat, lon (°), Golombek et al. (2020)

"(lat, lon) at distance Δ and azimuth az (°, clockwise from north) from (lat0, lon0)."
function destination(lat0, lon0, Δ, az)
    φ1, λ1, d, a = deg2rad(lat0), deg2rad(lon0), deg2rad(Δ), deg2rad(az)
    φ2 = asin(clamp(sin(φ1) * cos(d) + cos(φ1) * sin(d) * cos(a), -1, 1))
    λ2 = λ1 + atan(sin(a) * sin(d) * cos(φ1), cos(d) - sin(φ1) * sin(φ2))
    (rad2deg(φ2), rad2deg(λ2))
end

"""
    marsSpectra(mdl, psv, sh, params; source, stations, M, θstep) -> (ω, ωI, tlen, spec, Δ)

Spectra at surface `stations` [(lat, lon), …] (Z up, R away from the source, T), source = (lat, lon, depth km), moment tensor
`M` in N·m in this code's order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ), see `doubleCouple` / `fromGCMT` (dev/moonRSGT/lib), or a force
`F` in N (f_r, f_θ, f_φ) = (up, south, east) — a vertical force for impacts.
spec[c][iω, ist] in m·s (Dirac source time function). The pole disk is stored on a θ grid holding every station distance
exactly (sgtAt's order-5 Lagrange interpolation is then exact there) plus every θstep degrees.
"""
function marsSpectra(mdl, psv, sh, params; source, stations, M=nothing, F=nothing, θstep=1.0)
    R = MARS_R; lat, lon, depth = source
    Δ = [epicentralDistance(lat, lon, s...) for s in stations]
    θg = sort(unique(round.(vcat(collect(0.0:θstep:180.0), Δ); digits=9)))
    (M === nothing) == (F === nothing) && error("give either a moment tensor M or a force F")
    fam = M === nothing ? :force : :moment                               # impacts: a force at the surface
    disk = computeSGTDisk(psv, sh, mdl; family=fam, rs_km=R - depth, radii=(r_km=[R], side=[:upper]),
                          θdeg=θg, tlen=params["tlen"], fmax=params["fmax"],
                          omegaiTlen=params["omegaiTlen"], p=sourceOrderOf(params["scheme"]),
                          lmaxOf=moonLmaxOf(params, R), lcap=5000, verbose=false)
    Mc = fam === :moment ? collect(Float64, M) ./ 1e18 : collect(Float64, F) ./ 1e15   # code units (1e18 N·m, 1e15 N)
    Q = pointFromLatLon(R, depth, lat, lon)
    spec = Dict(c => zeros(ComplexF64, length(disk.ω), length(stations)) for c in (:Z, :R, :T))
    for (j, st) in enumerate(stations)
        Rcv = pointFromLatLon(R, 0.0, st...)
        for c in (:Z, :R, :T)
            n = collect(receiverDirection(c, Q, Rcv))
            for k in eachindex(disk.ω)
                spec[c][k, j] = 1e3 * dot(n, sgtAt(disk, k, Q, Mc, Rcv; which=:disp))
            end
        end
    end
    return (ω=disk.ω, ωI=disk.ωI, tlen=disk.tlen, spec=spec, Δ=Δ)
end

"""
    marsSeismograms(m; source, stations, M, params, recipes, configs, quantity=:velocity, halfDuration, systems)
        -> (t, Z, R, T, Δ, info, systems)

Time series (s; m, m/s or m/s²; columns = stations), Gaussian source time function of half-duration `halfDuration`
(s, default 1/(2 fmax)). Pass `systems` (from `marsSystems`) to reuse the operators for several sources.
"""
function marsSeismograms(m; source, stations, M=nothing, F=nothing, params=marsDSMParams(), recipes, configs, quantity=:velocity,
                         halfDuration=0.5 / params["fmax"], dt=1.0, systems=nothing, θstep=1.0)
    t0 = time()
    mdl, psv, sh = isnothing(systems) ? marsSystems(m, params; recipes=recipes, configs=configs) : systems
    t1 = time()
    s = marsSpectra(mdl, psv, sh, params; source=source, stations=stations, M=M, F=F, θstep=θstep)
    t2 = time()
    out = Dict{Symbol,Matrix{Float64}}(); tt = Float64[]
    for c in (:Z, :R, :T)
        cols = [moonTimeSeries(s.ω, s.ωI, s.tlen, s.spec[c][:, j]; dt=dt, halfDuration=halfDuration, quantity=quantity)
                for j in eachindex(stations)]
        tt = cols[1][1]; out[c] = hcat(last.(cols)...)
    end
    info = (systems_s=t1 - t0, solve_s=t2 - t1, nω=length(s.ω), lmax=moonLmaxOf(params, MARS_R)(maximum(s.ω)),
            dofsPSV=maximum(maximum, psv.dofmap), dofsSH=maximum(maximum, sh.dofmap))
    return (t=tt, Z=out[:Z], R=out[:R], T=out[:T], Δ=s.Δ, info=info, systems=(mdl, psv, sh))
end
