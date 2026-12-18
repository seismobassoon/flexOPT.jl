# dev/geodynamica_dec2026/stages/flute_notes.jl -- the flute of flute.jl with TONE HOLES: the first resonance
# for each fingering of the C4–C5 scale, against equal temperament. Rigid wall (flute.jl: the silver wall
# changes the resonances by < 0.05 Hz), pressure only (src/fluidSolid/fluidSolidUP.jl), OPT3.
#
# Hole positions: Boehm's schema (Boehm 1871, The Flute and Flute-Playing, transl. D. C. Miller 1922, as
# documented on www.mcgee-flutes.com "Boehm's Schema"): at A = 435 Hz the low-C hole (the foot) is 618.5 mm
# and the middle-C hole 335 mm from the cork, all positions following equal temperament from a datum
# 51.5 mm beyond the cork:  x_n = (618.5 + 51.5) 2^(−n/12) − 51.5 mm  (n semitones above C4).
# Diameter: 13.2 mm (Miller's measurements of Boehm's silver flutes, same source).
# 2-D equivalent: the half section is a channel, a round hole of diameter d in a bore of radius a becomes a
# slot of width w = d² / (4a) (same open-area / bore-area ratio, 4.6 mm here) -- a 2-D approximation; the
# hole chimney is the 0.4 mm wall (real tone holes have ~3 mm chimneys and keys above them: not modelled).
# Fingering (open-standing Boehm logic, simplified): for note n every hole n' ≤ n is open (below the sounding
# hole), the others closed. Output: frequency and Q of the first three resonances (pressure in the bore at 0.3 of the way from
# the embouchure to the sounding hole, source near the cork), the cents of f1 from 2^(n/12) × f(C4)_model, and
# from Boehm's A = 435 Hz pitch.
@isdefined(FluidSolidUP) || include(joinpath(@__DIR__, "..", "..", "..", "src", "fluidSolid", "fluidSolidUP.jl")); using .FluidSolidUP
@isdefined(FLUTE) || include(joinpath(@__DIR__, "flute.jl"))   # FLUTE geometry (and its cached run)
NOTES = (names=["C4", "D4", "E4", "F4", "G4", "A4", "B4", "C5"], n=[0, 2, 4, 5, 7, 9, 11, 12],
    datum=51.5e-3, lowC=618.5e-3, d=13.2e-3, A=435.0, dx=parse(Float64, get(ENV, "GEO_FLUTE_DX", "0.2e-3")),
    chimney=get(ENV, "GEO_FLUTE_CHIMNEY", "1") == "1")   # default: with the equivalent chimney (v2)
# chimney = true (v2): every opening (tone holes AND embouchure) gets a rigid 2-D chimney of height H chosen so
# that the slot has the shunt inertance of the real hole relative to the bore:
#     a (t + H) / w = S t_e / A_h,   t_e = t + 1.5 r (3-D hole with inner + outer end corrections, ~0.75 r each)
# (S bore area, A_h = π r², a half-bore, w slot width); the 2-D slot's own end corrections are neglected, so
# this H is an upper bound (holes too heavy, notes flat) and chimney = false (H = 0) a lower bound.
function fluteNotes(N)
  notesParams = Dict{String,Any}("stage" => "flutenotes", "codeVersion" => CODE_VERSION["flutenotes"], "flute" => FLUTE, "notes" => N)
  devRedo!("flutenotes", notesParams, GEO_CACHE_DIR, "flutenotes")
  myProduceOrLoad(notesParams, GEO_CACHE_DIR, "flutenotes") do cfg
    F = FLUTE; dx = N.dx; CI = CartesianIndex
    recipe = geoRecipe("2DsismoFreqIsoHetero")
    rh = N.d / 2; a = F.bore / 2; wS = N.d^2 / (4a)
    H = N.chimney ? (π * a^2) * (F.wall + 1.5rh) / (π * rh^2) * (wS / a) - F.wall : 0.0
    Nx = 1 + round(Int, F.L / dx); kI = 1 + round(Int, F.bore / 2 / dx); Nz = kI + round(Int, (F.wall + H) / dx)
    @printf("  chimney H = %.1f mm (Nz = %d)\n", 1e3 * H, Nz)
    shape = (Nx, Nz); Np = prod(shape); xs = ((1:Nx) .- 1) .* dx; zs = ((1:Nz) .- 1) .* dx
    asm = models -> geoAssemble(recipe, [m isa AbstractArray ? m : fill(m, shape) for m in models]; name="flutenotes")
    Kp, Mp = scalarBlocks(asm, shape, 1 / dx^2, 1.0); Z = spzeros(2Np, 2Np)
    w = N.d^2 / (4 * F.bore / 2)
    xh(n) = (N.lowC + N.datum) * 2.0^(-n / 12) - N.datum
    out = Dict{String,Any}("H" => H, "w" => w, "xh" => [xh(n) for n in N.n])
    f0 = NaN
    for (q, n) in enumerate(N.n)
        open_ = falses(Nx)
        open_ .|= [abs(xs[i] - F.emb.x) <= F.emb.w / 2 for i in 1:Nx]
        for m in 1:n                                   # holes of the semitones up to n (n = 0: none, foot only)
            open_ .|= [abs(xs[i] - xh(m)) <= w / 2 for i in 1:Nx]
        end
        fluid = falses(shape)
        for k in 1:Nz, i in 1:Nx
            fluid[i, k] = k <= kI || open_[i]
        end
        g = UPGrid(n=shape, dx=dx, fluid=fluid, solid=falses(shape), ρf=F.air.ρ, cf=F.air.c, λs=0.0, μs=0.0, ρs=1.0, ηf=F.eta)
        for i in 2:Nx-1
            push!(g.rows, (:pNeu, CI(i, 1), CI(0, 1)))
            if open_[i]
                push!(g.rows, (:pDir, CI(i, Nz)))
            else
                push!(g.rows, (:ifaceRigid, CI(i, kI), 1))
                for k in kI+1:Nz
                    open_[i-1] && push!(g.rows, (:pCopy, CI(i, k), CI(i - 1, k)))
                    open_[i+1] && push!(g.rows, (:pCopy, CI(i, k), CI(i + 1, k)))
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
        xm = F.emb.x + 0.3 * ((n == 0 ? F.L : xh(n)) - F.emb.x)   # 0.3 of the way: antinode-ish for modes 1–3
        iM = round(Int, xm / dx) + 1; kM = round(Int, F.mic.z * F.bore / dx) + 1
        fE = N.A * 2.0^((n - 9) / 12)                 # Boehm pitch (A = 435)
        S = UPSolver()
        resp(f) = (A = upOperator(g, 2π * f, Kp, Mp, Z, Z); bb = copy(b); bb[A[2]] .= 0; abs(upSolve!(S, A[1], bb)[upIndex(g, CI(iM, kM), 1)]))
        # peak of a sampled resonance: parabola in log|p| gives the frequency and, for a Lorentzian,
        # (d² log|p| / df²)(f0) = −1/γ², γ = f0 / 2Q  (half width at half power)
        function peakFit(fs, pm)
            i = clamp(argmax(pm), 2, length(pm) - 1); h = fs[2] - fs[1]
            l1, l2, l3 = log(pm[i-1]), log(pm[i]), log(pm[i+1])
            fpk = fs[i] + h * 0.5 * (l1 - l3) / (l1 - 2l2 + l3)
            curv = (l1 - 2l2 + l3) / h^2
            fpk, fpk / (2 * sqrt(max(-1 / curv, 1e-12))), maximum(pm)
        end
        modes = NTuple{3,Float64}[]; sweeps = Any[]
        t = @elapsed begin
            fs = collect(0.85fE:0.006fE:1.25fE); pm = resp.(fs); push!(sweeps, (fs, pm))
            push!(modes, peakFit(fs, pm)); f1 = modes[1][1]
            for (m, lo, hi, h) in ((2, 1.85, 2.15, 0.01), (3, 2.8, 3.2, 0.012))
                fs = collect(lo*f1:h*f1:hi*f1); pm = resp.(fs); push!(sweeps, (fs, pm)); push!(modes, peakFit(fs, pm))
            end
        end
        fpk = modes[1][1]
        n == 0 && (f0 = fpk)
        cM = 1200 * log2(fpk / (f0 * 2.0^(n / 12))); cB = 1200 * log2(fpk / fE)
        @printf("  %-3s hole at %5.1f mm: f1 %7.2f Hz (Q %4.0f), f2/f1 %.3f, f3/f1 %.3f; vs 2^(n/12) f(C4) %+5.0f cents; vs Boehm A435 %7.2f Hz %+5.0f cents (%.0f s)\n",
            N.names[q], 1e3 * (n == 0 ? F.L : xh(n)), fpk, modes[1][2], modes[2][1] / fpk, modes[3][1] / fpk, cM, fE, cB, t)
        out[N.names[q]] = Dict("sweeps" => sweeps, "modes" => modes, "fpk" => fpk, "centsModel" => cM, "centsBoehm" => cB)
    end
    out
  end
end
notesResult = fluteNotes(NOTES)

