# dev/geodynamica_dec2026/stages/flute_tune.jl -- TUNING the flute of flute_notes.jl (Nobu, 19 Dec: "C sounds
# like C#"). The notes of flute_notes (v2, equivalent chimneys) were 1–2 semitones sharp at A = 440 (measured
# fundamentals of the .wav: C4 281.7 Hz = C#4 +28 c, ..., C5 590 Hz = D5 +9 c) and unevenly spaced (−31 … +83
# cents from the model's own C4): the 2-D half section has no 3-D end corrections (embouchure ~50 mm in real
# flutes), and a 2-D slot is only an approximation of a round hole.
# What a flute maker does, done on the model: keep the tube, the embouchure, the hole diameter (13.2 mm, slot w = d²/4a)
# and its equivalent chimney (9.9 mm, flute_notes v2); calibrate (1) the embouchure chimney height H_e so that the
# all-closed fingering resonates at C4 = 261.63 Hz (A = 440, equal temperament): this is the 3-D embouchure end
# correction the 2-D section lacks (a first run with a chimney of the full 11 mm width needed H_e = 54.9 mm, which
# made the grid six times taller; the chimney is now 2.2 mm wide above the wall, same inertance ρH/w, five times
# shorter); then (2) for n = 1 … 12 in turn the POSITION x_n of hole n (holes below it,
# already tuned, stay open) so that fingering n resonates at 261.63 · 2^(n/12), starting from Boehm's position
# (which is for A = 435 and round holes). A first attempt calibrated the hole chimneys instead (positions fixed):
# the low holes would need a negative chimney (the 2-D slot plus chimney is already too heavy there), so the
# position is the tuning variable, as in instrument making.
# Secant in log f; first resonance from a 5-point sweep (±2 %, walked if the peak is at an edge) + parabola in
# log|p|, tolerance ±2 cents; the final fingerings get the fine sweep and three modes for the jet model.
@isdefined(FluidSolidUP) || include(joinpath(@__DIR__, "..", "..", "..", "src", "fluidSolid", "fluidSolidUP.jl")); using .FluidSolidUP
@isdefined(NOTES) || include(joinpath(@__DIR__, "flute_notes.jl"))

# Pass 2 (offsets): the jet sounds each note slightly above its resonance (pass 1, 19 Dec: +5.9 c on C4 … +6.7 c on
# B4, flute_time v3); the resonances are tuned to ET − offset so that the PLAYED notes sit on equal temperament.
# Pass 1 results (offsets = 0): H_e = 8.69 mm, positions xPass1 (m), used as starting values.
TUNE = (A=440.0, wEmb=2.2e-3, Hemb0=8.69e-3, tolCents=1.5, maxIter=8, Hmax=60e-3,
    offsets=Dict("C4" => 5.87, "hole1" => 5.97, "D4" => 6.06, "hole3" => 6.15, "E4" => 6.24, "F4" => 6.34, "hole6" => 6.39,
        "G4" => 6.44, "hole8" => 6.48, "A4" => 6.52, "hole10" => 6.58, "B4" => 6.65, "C5" => 6.51),
    xStart=[0.56625, 0.53154, 0.49908, 0.46846, 0.43944, 0.41219, 0.38638, 0.36206, 0.33911, 0.31749, 0.29702, 0.27796])

"First three resonances of the fingering with holes `open` (indices into the hole list, 0 = embouchure) and chimney
heights H (vector, entry 1 = embouchure, entry 1+m = hole m)."
function tuneResonator(Hs, Xs, nOpen; f1guess, nmodes=1)
    F = FLUTE; N = NOTES; dx = N.dx; CI = CartesianIndex
    a = F.bore / 2; w = N.d^2 / (4a)
    xh(m) = Xs[m]
    Nx = 1 + round(Int, F.L / dx); kI = 1 + round(Int, a / dx)
    # ftop[i]: highest fluid node of column i; opn[i]: p = 0 there (open hole) or rigid lid (closed)
    xs = ((1:Nx) .- 1) .* dx; kW = kI + round(Int, F.wall / dx)
    ftop = fill(kI, Nx); opn = falses(Nx)
    for i in 1:Nx
        if abs(xs[i] - F.emb.x) <= F.emb.w / 2               # embouchure: full width through the wall, then a narrow
            if abs(xs[i] - F.emb.x) <= TUNE.wEmb / 2         # chimney (width wEmb, height H_e) open at its top
                ftop[i] = kI + round(Int, (F.wall + Hs[1]) / dx); opn[i] = true
            else
                ftop[i] = kW                                  # lid at the outer face of the wall
            end
        end
        for m in 1:nOpen
            abs(xs[i] - xh(m)) <= w / 2 && (ftop[i] = kI + round(Int, (F.wall + Hs[1+m]) / dx); opn[i] = true)
        end
    end
    Nz = maximum(ftop); shape = (Nx, Nz); Np = prod(shape); zs = ((1:Nz) .- 1) .* dx
    recipe = geoRecipe("2DsismoFreqIsoHetero")
    asm = models -> geoAssemble(recipe, [m isa AbstractArray ? m : fill(m, shape) for m in models]; name="flutetune")
    Kp, Mp = scalarBlocks(asm, shape, 1 / dx^2, 1.0); Z = spzeros(2Np, 2Np)
    fluid = falses(shape)
    for k in 1:Nz, i in 1:Nx
        fluid[i, k] = k <= ftop[i]
    end
    g = UPGrid(n=shape, dx=dx, fluid=fluid, solid=falses(shape), ρf=F.air.ρ, cf=F.air.c, λs=0.0, μs=0.0, ρs=1.0, ηf=F.eta)
    for i in 2:Nx-1
        push!(g.rows, (:pNeu, CI(i, 1), CI(0, 1)))
        if opn[i]
            push!(g.rows, (:pDir, CI(i, ftop[i])))
        else
            push!(g.rows, (:ifaceRigid, CI(i, ftop[i]), 1))
            for k in ftop[i]+1:Nz, j in (i - 1, i + 1)
                ftop[j] >= k && push!(g.rows, (:pCopy, CI(i, k), CI(j, k)))
            end
        end
    end
    for k in 1:kI
        push!(g.rows, (:pNeu, CI(1, k), CI(1, 0)), (:pDir, CI(Nx, k)))
    end
    b = zeros(ComplexF64, 3Np)
    for k in 1:kI-1, i in 1:Nx
        b[LinearIndices(shape)[i, k]] = exp(-((xs[i] - F.src.x)^2 + (zs[k] - F.src.z * F.bore)^2) / (2(2dx)^2))
    end
    xm = F.emb.x + 0.3 * ((nOpen == 0 ? F.L : xh(nOpen)) - F.emb.x)
    iM = round(Int, xm / dx) + 1; kM = round(Int, F.mic.z * F.bore / dx) + 1
    S = UPSolver()
    resp(f) = (A = upOperator(g, 2π * f, Kp, Mp, Z, Z); bb = copy(b); bb[A[2]] .= 0; abs(upSolve!(S, A[1], bb)[upIndex(g, CI(iM, kM), 1)]))
    function peakFit(fs, pm)
        i = clamp(argmax(pm), 2, length(pm) - 1); h = fs[2] - fs[1]
        l1, l2, l3 = log(pm[i-1]), log(pm[i]), log(pm[i+1])
        fpk = fs[i] + h * 0.5 * (l1 - l3) / (l1 - 2l2 + l3); curv = (l1 - 2l2 + l3) / h^2
        fpk, fpk / (2 * sqrt(max(-1 / curv, 1e-12))), maximum(pm)
    end
    modes = NTuple{3,Float64}[]; sweeps = Any[]
    if nmodes == 1                                           # secant steps: 5 points (±2 %), walk if the peak is at an edge
        fs = collect((0.98:0.01:1.02) .* f1guess); pm = resp.(fs)
        for _ in 1:15
            j = argmax(pm)
            j == 1 ? (pushfirst!(fs, fs[1] - 0.01 * f1guess); pushfirst!(pm, resp(fs[1]))) :
            j == length(pm) ? (push!(fs, fs[end] + 0.01 * f1guess); push!(pm, resp(fs[end]))) : break
        end
    else                                                     # final check: fine sweep ±6 %
        fs = collect((0.97:0.004:1.03) .* f1guess); pm = resp.(fs)
    end
    push!(sweeps, (fs, pm)); push!(modes, peakFit(fs, pm)); f1 = modes[1][1]
    if nmodes == 3
        for (lo, hi, h) in ((1.90, 2.12, 0.01), (2.85, 3.17, 0.012))
            fs = collect((lo:h:hi) .* f1); pm = resp.(fs); push!(sweeps, (fs, pm)); push!(modes, peakFit(fs, pm))
        end
    end
    modes, sweeps, Nz
end

function tuneFlute(T)
    N = NOTES; F = FLUTE; a = F.bore / 2; rh = N.d / 2; w = N.d^2 / (4a)
    H0 = (π * a^2) * (F.wall + 1.5rh) / (π * rh^2) * (w / a) - F.wall          # flute_notes' equivalent chimney
    Hs = fill(H0, 13); log_ = String[]
    Hs[1] = T.Hemb0                                          # embouchure: first guess (a 55 mm chimney of the full 11 mm width gave C4; same inertance H/w)
    X0 = [(N.lowC + N.datum) * 2.0^(-m / 12) - N.datum for m in 1:12]          # Boehm (A = 435)
    Xs = T.xStart === nothing ? copy(X0) : [(x + 0.06) * 2.0^(get(T.offsets, "x", 6.2) / 1200) - 0.06 for x in T.xStart]
    target(nm, n) = T.A * 2.0^((n - 9) / 12) * 2.0^(-get(T.offsets, nm, 0.0) / 1200)
    say(l) = (println(l); flush(stdout); push!(log_, l))
    for (q, n) in enumerate(N.n)                              # n = 0, 2, 4, 5, ... (scale fingerings)
        # holes of the semitones skipped by the scale are tuned too (they are open below the sounding hole)
        for m in (q == 1 ? (0,) : (N.n[q-1]+1):n)
            nm = m == n ? N.names[q] : "hole$m"
            ft = target(nm, m)
            # m = 0: embouchure chimney H (f decreases with H); m ≥ 1: position x_m of hole m (f decreases with x),
            # secant in log f; first guess from f ∝ 1/(x + c), c ≈ 60 mm (embouchure end correction + head)
            get_() = m == 0 ? Hs[1] : Xs[m]
            set_(v) = m == 0 ? (Hs[1] = v) : (Xs[m] = v)
            lo, hi = m == 0 ? (0.0, T.Hmax) : (m == 1 ? 0.25 : 0.12, m == 1 ? F.L - 0.02 : Xs[m-1] - N.d)
            v1 = get_(); f1 = tuneResonator(Hs, Xs, m; f1guess=ft)[1][1][1]
            say(@sprintf("    %-6s step 0: %s = %6.2f mm -> %7.2f Hz (%+6.1f c)", nm, m == 0 ? "H" : "x", 1e3v1, f1, 1200log2(f1 / ft)))
            v2 = m == 0 ? clamp(v1 * (f1 / ft)^4, lo, hi) : clamp((v1 + 0.06) * (f1 / ft) - 0.06, lo, hi)
            it = 0
            while abs(1200log2(f1 / ft)) > T.tolCents && it < T.maxIter
                set_(v2); f2 = tuneResonator(Hs, Xs, m; f1guess=ft)[1][1][1]; it += 1
                say(@sprintf("    %-6s step %d: %s = %6.2f mm -> %7.2f Hz (%+6.1f c)", nm, it, m == 0 ? "H" : "x", 1e3v2, f2, 1200log2(f2 / ft)))
                abs(1200log2(f2 / ft)) <= T.tolCents && (f1 = f2; v1 = v2; break)
                sl = (log(f2) - log(f1)) / (v2 - v1)
                v1, f1 = v2, f2
                v2 = (isfinite(sl) && sl != 0) ? clamp(v2 + (log(ft) - log(f2)) / sl, lo, hi) : clamp(v2 + (m == 0 ? 1e-3 : -2e-3) * sign(ft - f2), lo, hi)
            end
            set_(v1)
            say(@sprintf("  %-6s target %7.2f Hz: %s = %6.2f mm (Boehm %6.2f), resonance %7.2f Hz (%+5.1f c), %d secant steps",
                nm, ft, m == 0 ? "H_emb" : "x", 1e3v1, 1e3 * (m == 0 ? T.Hemb0 : X0[m]), f1, 1200log2(f1 / ft), it))
        end
    end
    out = Dict{String,Any}("H" => Hs, "H0" => H0, "x" => Xs, "xBoehm" => X0, "log" => log_)
    for (q, n) in enumerate(N.n)
        ft = T.A * 2.0^((n - 9) / 12)
        modes, sweeps, _ = tuneResonator(Hs, Xs, n; f1guess=ft, nmodes=3)
        out[N.names[q]] = Dict("modes" => modes, "sweeps" => sweeps, "fpk" => modes[1][1], "centsET" => 1200log2(modes[1][1] / ft))
        @printf("  %-3s tuned: f1 %7.2f Hz (%+5.1f c from ET A440), f2/f1 %.3f, f3/f1 %.3f, Q %4.0f\n", N.names[q], modes[1][1],
            1200log2(modes[1][1] / ft), modes[2][1] / modes[1][1], modes[3][1] / modes[1][1], modes[1][2])
    end
    out
end

tuneParams = Dict{String,Any}("stage" => "flutetune", "codeVersion" => CODE_VERSION["flutetune"], "flute" => FLUTE, "notes" => NOTES, "tune" => TUNE)
devRedo!("flutetune", tuneParams, GEO_CACHE_DIR, "flutetune")
tunedResult = myProduceOrLoad(cfg -> tuneFlute(TUNE), tuneParams, GEO_CACHE_DIR, "flutetune")
