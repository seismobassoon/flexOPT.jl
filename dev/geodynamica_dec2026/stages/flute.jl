# dev/geodynamica_dec2026/stages/flute.jl -- a parametric concert flute (Boehm-like), air + silver wall,
# rigid wall vs coupled air–metal, frequency domain with the new entry 2DsismoFreqIsoHetero (P-SV, 2-D).
#
# Geometry (approximate, published orders of magnitude, not a specific instrument): cylindrical bore
# 19 mm, silver wall 0.4 mm, cork-to-foot length 0.62 m, embouchure hole 11 mm along the axis centred
# 17 mm from the cork; all keys closed (lowest note). Sources of the numbers: Fletcher & Rossing,
# The Physics of Musical Instruments (2nd ed., 1998), ch. 16; Wolfe et al., UNSW "Flute acoustics"
# pages (www.phys.unsw.edu.au/music/flute). Parameters in FLUTE (metres) -- a mesh can replace
# fluteMask later.
#
# Model (v5, u + P): 2-D section through the axis, upper half only (symmetry axis: ∂z p = 0), plane strain.
# PRESSURE in the air (OPT3 scalar Helmholtz), DISPLACEMENT in the silver (OPT3 elastic), coupled on the
# inner wall face by σxz = 0, σzz = −p, ∂z p = ρ ω² uz (src/fluidSolid/fluidSolidUP.jl, validated on a closed
# air channel -- 1720 / 3430 Hz for 1715 / 3430, no spurious mode -- and on the ocean column, 2.0 %).
# (v1–v4 used displacements in the air, μ = 0: spurious slow modes; see the README.)
# Outer face: free (vacuum) + hoop spring E h / a² (a cylinder resists breathing with this membrane
# stiffness; plane-strain plates without it show spurious flexural resonances, seen at 1.5 kHz in v3).
# Embouchure hole: air up to the outer face, p = 0 there; hole edges: ∂p/∂x ≈ 0 into the wall (p copied),
# wall clamped at the edge (approximation). Cork: ∂p/∂x = 0, wall held; foot end open: p = 0.
# Rigid case: the same with u = 0 and ∂z p = 0 on the inner face (no silver).
# Losses: hysteretic, η_air = FLUTE.eta (illustrative, sets the peak widths), η_silver = FLUTE.etaS.
# Source: monopole in the air near the cork, microphone at the cork (pressure antinode of every mode).
# Output: pressure spectrum, impulse response (inverse DFT), .wav (src/sonification.jl): rigid then coupled.
@isdefined(FluidSolidUP) || include(joinpath(@__DIR__, "..", "..", "..", "src", "fluidSolid", "fluidSolidUP.jl")); using .FluidSolidUP
@isdefined(sonification) || include(joinpath(@__DIR__, "..", "..", "..", "src", "sonification.jl")); using .sonification

FLUTE = (dx=parse(Float64, get(ENV, "GEO_FLUTE_DX", "0.2e-3")), L=0.62, bore=19.0e-3, wall=0.4e-3,
    emb=(x=0.017, w=0.011), air=(ρ=1.2, c=343.0), silver=(ρ=10490.0, E=83e9, ν=0.37), eta=0.03, etaS=0.002,
    df=4.0, fmax=parse(Float64, get(ENV, "GEO_FLUTE_FMAX", "1200.0")), fmin=parse(Float64, get(ENV, "GEO_FLUTE_FMIN", "4.0")), hoop=true,
    src=(x=0.006, z=0.25), mic=(x=0.45, z=0.25))   # x in m from the cork, z as a fraction of the bore
# v3 lesson: with the source AND the microphone under the open embouchure hole the pressure is
# released there (p ≈ 0 nearby) and the spectrum was flat to 0.1 %: no resonance visible. v4 drives
# and listens at the cork, a pressure antinode of every mode (input-impedance-like response).
# v5 lesson: with the microphone ON the source the 2-D near field (log singularity) dominates and the
# resonances were 1 % ripples; the microphone is now in the bore at 0.45 m (transfer response).

fluteParams = Dict{String,Any}("stage" => "flute", "codeVersion" => CODE_VERSION["flute"], "flute" => FLUTE)
devRedo!("flute", fluteParams, GEO_CACHE_DIR, "flute")
fluteResult = myProduceOrLoad(fluteParams, GEO_CACHE_DIR, "flute") do cfg
    F = FLUTE; dx = F.dx
    recipe = geoRecipe("2DsismoFreqIsoHetero")
    Nx = 1 + round(Int, F.L / dx); kI = 1 + round(Int, F.bore / 2 / dx); Nz = kI + round(Int, F.wall / dx)
    shape = (Nx, Nz); Np = Nx * Nz
    xs = ((1:Nx) .- 1) .* dx; zs = ((1:Nz) .- 1) .* dx
    hole = [abs(xs[i] - F.emb.x) <= F.emb.w / 2 for i in 1:Nx]
    S = F.silver; μs = S.E / (2(1 + S.ν)); λs = S.E * S.ν / ((1 + S.ν) * (1 - 2S.ν))
    asm = models -> geoAssemble(recipe, [m isa AbstractArray ? m : fill(m, shape) for m in models]; name="flute")
    Kp, Mp = scalarBlocks(asm, shape, 1 / dx^2, 1.0)
    Ku, Mu, _ = elasticBlocks(asm, shape, λs / dx^2, μs / dx^2, 1.0)
    Kh = F.hoop ? S.E * F.wall / (F.bore / 2)^2 : 0.0
    function grid(rigid)
        fluid = falses(shape); solid = falses(shape)
        for k in 1:Nz, i in 1:Nx
            fluid[i, k] = k <= kI || hole[i]
            solid[i, k] = !rigid && k >= kI && !hole[i]
        end
        CI = CartesianIndex
        g = UPGrid(n=shape, dx=dx, fluid=fluid, solid=solid, ρf=F.air.ρ, cf=F.air.c, λs=λs, μs=μs, ρs=S.ρ,
            ηf=F.eta, ηs=F.etaS)
        for i in 2:Nx-1
            push!(g.rows, (:pNeu, CI(i, 1), CI(0, 1)))
            hole[i] && push!(g.rows, (:pDir, CI(i, Nz)))
            if !hole[i]
                push!(g.rows, rigid ? (:ifaceRigid, CI(i, kI), 1) : (:iface, CI(i, kI), 1))
                rigid || push!(g.rows, (:free, CI(i, Nz), -1, Kh))
                for k in kI+1:Nz                     # p next to the hole edge: copied from the hole (∂p/∂x ≈ 0)
                    hole[i-1] && push!(g.rows, (:pCopy, CI(i, k), CI(i - 1, k)))
                    hole[i+1] && push!(g.rows, (:pCopy, CI(i, k), CI(i + 1, k)))
                end
            end
        end
        for k in 1:Nz
            k <= kI && push!(g.rows, (:pNeu, CI(1, k), CI(1, 0)), (:pDir, CI(Nx, k)))     # cork, open foot
            k >= kI && push!(g.rows, (:uPin, CI(1, k)), (:uPin, CI(Nx, k)))             # wall held at both ends
        end
        g
    end
    b0 = zeros(ComplexF64, 3Np)
    xS, zS, σS = F.src.x, F.src.z * F.bore, 2dx
    for k in 1:kI-1, i in 1:Nx
        b0[LinearIndices(shape)[i, k]] = exp(-((xs[i] - xS)^2 + (zs[k] - zS)^2) / (2σS^2))
    end
    iM = max(2, round(Int, F.mic.x / dx) + 1); kM = round(Int, F.mic.z * F.bore / dx) + 1
    freqs = collect(F.fmin:F.df:F.fmax)
    out = Dict{String,Any}("freqs" => freqs, "Nx" => Nx, "Nz" => Nz, "dx" => dx)
    for case in ("rigid", "coupled")
        g = grid(case == "rigid"); pm = ComplexF64[]; solver = UPSolver()
        t = @elapsed for f in freqs
            A, sp = upOperator(g, 2π * f, Kp, Mp, Ku, Mu)
            b = copy(b0); b[sp] .= 0
            push!(pm, upSolve!(solver, A, b)[upIndex(g, CartesianIndex(iM, kM), 1)])
        end
        @printf("  %-7s: %d × %d nodes (%d unknowns), %d frequencies, %.1f s\n", case, Nx, Nz, 3Np, length(freqs), t)
        out[case] = pm
    end
    out
end

let r = fluteResult, F = FLUTE
    f = r["freqs"]; c = F.air.c
    peaks(a) = [i for i in 2:length(a)-1 if a[i] > a[i-1] && a[i] > a[i+1] && a[i] > 0.05maximum(a)]
    # impulse response: spectrum × Gaussian taper, Hermitian, inverse FFT
    nf = round(Int, F.fmax / F.df); fs = 2F.fmax * 2; nt = round(Int, fs / F.df); dt = 1 / fs
    function impulse(pm)
        spec = zeros(ComplexF64, nt ÷ 2 + 1)
        for (q, fq) in enumerate(f)
            j = round(Int, fq / F.df) + 1
            j <= length(spec) && (spec[j] = pm[q] * exp(-(fq / (0.6F.fmax))^2))
        end
        # real inverse DFT (direct sum, small), e^{iωt} convention: h(t) = Σ Re(S e^{iωt})
        [real(spec[1]) + 2sum(real(spec[j] * exp(2π * im * (j - 1) * (n - 1) / nt)) for j in 2:length(spec)) for n in 1:nt] ./ nt
    end
    hr = impulse(r["rigid"]); hc = impulse(r["coupled"]); tt = (0:nt-1) .* dt
    fig = Figure(size=(1300, 1100), fontsize=13)
    ax1 = Axis(fig[1, 1:2], yscale=log10, xlabel="frequency (Hz)", ylabel="|p| in the bore (arb.)",
        title=@sprintf("(a) pressure in the bore at %.2f m, source near the cork:", F.mic.x) * @sprintf(" concert flute, bore %.0f mm, silver wall %.1f mm, length %.2f m, all keys closed", F.bore * 1e3, F.wall * 1e3, F.L))
    lines!(ax1, f, abs.(r["rigid"]), color=:gray30, linewidth=1.5, label="rigid wall")
    lines!(ax1, f, abs.(r["coupled"]), color=:dodgerblue, linewidth=1.2, linestyle=:dash, label="coupled air–silver wall")
    axislegend(ax1, position=:rt, labelsize=11, framevisible=false)
    ax2 = Axis(fig[2, 1], xlabel="time (ms)", ylabel="p (arb.)", title="(b) impulse response (inverse FFT), rigid")
    ax3 = Axis(fig[2, 2], xlabel="time (ms)", ylabel="p (arb.)", title="(c) impulse response, coupled")
    sel = tt .<= 0.1
    ax4 = Axis(fig[3, 1:2], xlabel="frequency (Hz)", ylabel="|p coupled| / |p rigid| − 1",
        title="(d) effect of the elastic silver wall on the spectrum")
    lines!(ax4, f, abs.(r["coupled"]) ./ abs.(r["rigid"]) .- 1, color=:black)
    lines!(ax2, tt[sel] .* 1e3, hr[sel], color=:gray30); lines!(ax3, tt[sel] .* 1e3, hc[sel], color=:dodgerblue); linkyaxes!(ax2, ax3)
    Label(fig[0, 1:2], @sprintf("Flute, OPT3 2DsismoFreqIsoHetero, u + P (plane strain, half section, dx = %.2f mm, %d × %d nodes): pressure in the air, displacement in the silver, hoop spring; air loss η = %.2f (illustrative)", r["dx"] * 1e3, r["Nx"], r["Nz"], F.eta), fontsize=12)
    geoSave(fig, "flute_air_metal")
    pr = f[peaks(abs.(r["rigid"]))]; pc = f[peaks(abs.(r["coupled"]))]
    @printf("  rigid peaks (Hz):   %s\n  coupled peaks (Hz): %s\n", join(round.(Int, pr), " "), join(round.(Int, pc), " "))
    pint(a, i) = f[i] + F.df * 0.5 * (log(a[i-1]) - log(a[i+1])) / (log(a[i-1]) - 2log(a[i]) + log(a[i+1]))   # parabolic
    ar, ac = abs.(r["rigid"]), abs.(r["coupled"])
    for i in peaks(ar)
        j = argmax(ac[max(1, i - 2):min(end, i + 2)]) + max(1, i - 2) - 1
        @printf("    peak %.2f Hz (rigid) -> %.2f Hz (coupled), height ratio %.4f\n", pint(ar, i), pint(ac, j), ac[j] / ar[i])
    end
    @printf("  max | |coupled|/|rigid| − 1 | = %.2e\n", maximum(abs.(ac ./ ar .- 1)))
    # sound: rigid, then coupled, each impulse repeated 4 times (0.5 s apart), real time (acceleration 1)
    rep(h) = vcat([vcat(h, zeros(round(Int, 0.5 / dt) - length(h) > 0 ? round(Int, 0.5 / dt) - length(h) : 0)) for _ in 1:4]...)
    sr = sonify_signal(rep(hr), dt; acceleration=1.0); sc = sonify_signal(rep(hc), dt; acceleration=1.0)
    wdir = joinpath(DEV_OUTPUT_DIR[], "sounds"); mkpath(wdir)
    write_sonification(joinpath(wdir, "flute_rigid.wav"), sr)
    write_sonification(joinpath(wdir, "flute_coupled.wav"), sc)
    write_sonification(joinpath(wdir, "flute_rigid_then_coupled.wav"), concatenate_audio(sr, sc; gap_seconds=0.6))
    println("  sounds: ", wdir)
end
