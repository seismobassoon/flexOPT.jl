# dev/enzyme_jan2027/slopeRun.jl -- rain on Karakuni-dake (Kirishima): steady state under the mean rain, then a storm.
#   SLOPE_DX=5 julia --project=. -t4 dev/enzyme_jan2027/slopeRun.jl          -> slope_5.jld2
# Ground: one homogeneous medium, illustrative values (not measured on Kirishima). Lengths in m, times in h.
isdefined(Main, :Slope) || include(joinpath(@__DIR__, "lib", "slopeSetup.jl"))
isdefined(Main, :SLOPE_GHOSTS) || (SLOPE_GHOSTS = (;))
let Δ = parse(Float64, get(ENV, "SLOPE_DX", "5"))
    tab = poissonTables(2); L, h = readProfile(; base=1225)                          # closed bottom at 1225 m
    soil = VanGenuchten(0.05, 0.35, 0.1, 2.0); Ks = 0.036                            # 1e-5 m/s
    mean = 0.0005; storm = 0.020; hours = 48.0; after = 240.0                        # 0.5 mm/h (4.4 m/year), 20 mm/h during 2 days, then 10 days
    t0 = time(); p = Slope(tab, soil, h, L, Δ; Ks=(x, z) -> Ks, κ=1.0, SLOPE_GHOSTS...); nz = p.nq[2, :]
    @printf("Δ = %g m: %d x %d, %d unknowns, %d rows cut or not, build %.1f s, self-check %.0e\n", Δ, p.shape..., length(p.own), length(p.rows), time() - t0, p.selfcheck)
    area = sum(p.Γ); @printf("ground area %.2f m2 (integral of h: %.2f), horizontal length of the surface %.6f m\n", area, sum(h.(0.5:1:L)), sum(nz .* p.ds))
    H = fill(150.0, length(p.own)); t0 = time()
    n, its = slopeMarch!(H, p, _ -> mean .* nz, 1e9, 10.0; tol=1e-9)
    out, ψ = surfaceOut(p, H)
    @printf("steady state: %d steps, %d Newton iterations, %.1f s; rain %.5f, springs %.5f m2/h; springs for x > %.0f m\n", n, its, time() - t0, mean * L, sum(out),
        minimum(p.xq[1, out .> 0]; init=Inf))
    H0 = copy(H); S0 = storage(p, H); series = NTuple{5,Float64}[]; snaps = Dict(0.0 => copy(H)); t0 = time(); inn = 0.0; gone = 0.0; its = n = 0; tnow = 0.0
    for (stop, rate) in ((12.0, storm), (24.0, storm), (hours, storm), (hours + 48, mean), (hours + after, mean))
        k = slopeMarch!(H, p, _ -> rate .* nz, stop - tnow, 0.02; tol=1e-9, dtmax=6.0, record=(t, dt, H, o) -> begin
            inn += dt * rate * L; gone += dt * o; push!(series, (tnow + t, rate * L, o, storage(p, H), maximum(p.B' * (p.E * H .- p.z))))
        end)
        n += k[1]; its += k[2]; tnow = stop; snaps[stop] = copy(H)
    end
    stored = storage(p, H) - S0
    @printf("storm: %d steps, %d Newton iterations, %.1f s\n", n, its, time() - t0)
    @printf("water balance [m2]: rain %.4f, left by the surface %.4f, stored %.4f, difference %.1e of the rain\n", inn, gone, stored, (inn - gone - stored) / inn)
    th(H) = waterContent(p, H)
    for t in sort(collect(keys(snaps))); G = snaps[t]; o, ψ = surfaceOut(p, G)
        @printf("  t = %5.0f h: outflow %.4f m2/h, saturated surface from x = %.0f m, highest surface head %.3f m, water added %.2f m2\n", t, sum(o), minimum(p.xq[1, ψ .> 0]; init=Inf), maximum(ψ), storage(p, G) - S0)
    end
    jldsave(joinpath(@__DIR__, "slope_$(round(Int, 10Δ)).jld2"); Δ, shape=p.shape, x=p.x, zl=p.zlevels, own=p.own, snaps, series, area, hs=h.(p.x), theta=Dict(t => th(G) for (t, G) in snaps), zq=p.xq, mean, storm, L)
end
