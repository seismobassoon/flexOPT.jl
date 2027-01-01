# Stage 3a: plane S wave in a column periodic in x and y (KA CPU, Float64): amplitude decay against the Q put in.
#   stage3.jl OPT3|OPT5
include("march.jl"); include("models.jl")
sc = ARGS[1]; F = marchFunctions(sc, Float64; degree=2); nz = 1080; n = (3, 3, nz); P = 80; T0 = 80.0; steps = 3350
m = heteroModel(n; amp=0.0, cfl=0.3); vs = 0.3 / sqrt(3.0); z1, z2 = 340, 780; Δ = z2 - z1
rx = relaxation((2π / 3T0, 2π * 3 / T0)); @printf("%s relaxation: a %s, y %s, misfit of 1/Q in the band %.1f %%\n", sc, round.(rx.a; digits=4), round.(rx.y; digits=3), 100rx.misfit)
src = (node=[CartesianIndex(i, j, 300) for i in 1:3, j in 1:3], dir=(1.0, 0.0, 0.0), values=sourceValues(steps; T0)); rec = [CartesianIndex(2, 2, z1), CartesianIndex(2, 2, z2)]
run(att) = Base.invokelatest(heteroMarch, F, m, steps; P, damping=3.0 / P^2, source=src, receivers=rec, atten=att, periodicXY=true, warm=false)
# each arrival windowed (cosine tapers of 80 steps), so that nothing coming back from the sponge is read
arr(i) = ((z1, z2)[i] - 300) / vs + 1.2T0
win(i, s) = (d = s - arr(i); d < -230 || d > 440 ? 0.0 : d < -150 ? 0.5 - 0.5cos(π * (d + 230) / 80) : d > 360 ? 0.5 + 0.5cos(π * (d - 360) / 80) : 1.0)
spec(r, i, θ) = sum(win(i, s) * r.traces[1, i, s] * cis(-θ * s) for s in 1:steps)
el = run(nothing); @printf("  tail/peak at receiver 2: %.1e\n", maximum(abs, el.traces[1, 2, end-50:end]) / maximum(abs, el.traces[1, 2, :]))
for Q0 in (300.0, 100.0, 50.0)
    r = run((invQ=fill(1 / Q0, n), relax=rx))
    @printf("%s Q input %.0f: max|u| end %.1e, finite %s\n", sc, Q0, r.amax, isfinite(r.amax))
    for T in (130.0, 80.0, 50.0, 35.0)
        θ = 2π / T; H = spec(r, 2, θ) / spec(r, 1, θ); He = spec(el, 2, θ) / spec(el, 1, θ)
        M = 1 - rx.S(θ) / Q0; k = θ / (vs * sqrt(M)); kc = θ / vs                      # theory: complex modulus of the recursion
        Qm = θ * Δ / (2vs) / -log(abs(H / He)); Qth = real(M) / imag(M)
        ph = angle((H / He) / cis(-real(k - kc) * Δ)); 
        @printf("   period %4.0f steps: amplitude ratio %.4f (elastic %.4f), theory exp(Im k Δ) %.4f; Q from decay %.1f (elastic vs), Q of the modulus %.1f; phase misfit %.3f rad\n",
            T, abs(H), abs(He), exp(imag(k) * Δ), Qm, Qth, ph)
    end
    flush(stdout)
end
