# application/InverseLab/pluto/MarsCore.jl — Mars in 1-D for the Pluto notebook 08_Mars.jl. Claude-authored, Dec 2026.
# A port of the web lab's lab-mars-core.js and lab-mars-fd.js (same model conventions, same numbers), in plain Julia
# (LinearAlgebra only), so that the notebook stays self-contained. Nothing in src/ is used or touched.
#
#   model:       MarsModel (depths d1, d2, core radius rc, molten layer hm; per layer: vp, vs, rho as [top, bottom], zoa)
#   forward:     arrivals (rays in constant-velocity shells, exact Δ(p) by bisection), massMoI, nuExpected (three flavours)
#   derivatives: shellTimes (∂T/∂ln v = −time in each shell), nuKernel (finite differences per slice), geoKernels (exact)
#   waveforms:   fdRun — SH and P-SV velocity-stress finite differences in a polar slice (r, θ) of the 1-D planet

using LinearAlgebra

const MARS_R = 3389.5                       # km (NASA fact sheet)
const LAYERS = (:crust, :umantle, :lmantle, :molten, :core)
const PHASES = ("P", "S", "PP", "SS", "PcP", "ScS", "PKP", "SKS")

mutable struct MarsModel
    d1::Float64; d2::Float64; rc::Float64; hm::Float64
    L::Dict{Symbol,Dict{Symbol,Any}}
end
Base.copy(m::MarsModel) = MarsModel(m.d1, m.d2, m.rc, m.hm, Dict(k => Dict(q => (w isa AbstractVector ? copy(w) : w) for (q, w) in v) for (k, v) in m.L))
lay(vp, vs, rho, zoa) = Dict{Symbol,Any}(:vp => Float64.(vp), :vs => Float64.(vs), :rho => Float64.(rho), :zoa => Float64(zoa))
"Simplified published-type Mars (InSight era), rounded: our pick (as the web lab's reference model)."
refModel() = MarsModel(40, 1000, 1650, 150, Dict(:crust => lay([4.0, 6.2], [2.3, 3.5], [2.60, 2.95], 0.496),
    :umantle => lay([7.8, 8.4], [4.40, 4.65], [3.35, 3.64], 0.494), :lmantle => lay([8.9, 9.3], [4.90, 5.10], [3.84, 4.04], 0.494),
    :molten => lay([5.3, 5.5], [0, 0], [4.05, 4.10], 0.490), :core => lay([4.9, 5.3], [0, 0], [6.59, 6.94], 0.466)))
"What students start from: a plain, older-textbook Mars."
startModel() = MarsModel(50, 1000, 1830, 0, Dict(:crust => lay([5.5, 5.5], [3.2, 3.2], [2.9, 2.9], 0.5),
    :umantle => lay([8.0, 8.0], [4.5, 4.5], [3.5, 3.5], 0.5), :lmantle => lay([8.0, 8.0], [4.5, 4.5], [3.5, 3.5], 0.5),
    :molten => lay([5.0, 5.0], [0, 0], [4.0, 4.0], 0.5), :core => lay([5.0, 5.0], [0, 0], [6.0, 6.0], 0.5)))

bounds(m) = (r1 = MARS_R - m.d1; r2 = MARS_R - m.d2; rcm = m.rc + max(0, m.hm);
    Dict(:crust => (MARS_R, r1), :umantle => (r1, r2), :lmantle => (r2, rcm), :molten => (rcm, m.rc), :core => (m.rc, 0.0)))
checkModel(m) = m.d1 > 1 && m.d2 > m.d1 + 1 && MARS_R - m.d2 > m.rc + m.hm + 1 && m.rc > 100 && m.hm >= 0
function layerAt(m, r)
    b = bounds(m)
    for k in LAYERS
        t, u = b[k]; (t - u > 1e-9 && r <= t + 1e-9 && r >= u - 1e-9) && return k
    end
    :core
end
"Property at radius r (km): linear in radius inside each layer."
function prop(m, r, key::Symbol)
    k = layerAt(m, r); t, u = bounds(m)[k]; v = m.L[k][key]
    key == :zoa && return v
    f = t > u ? clamp((t - r) / (t - u), 0, 1) : 0.0
    v[1] + (v[2] - v[1]) * f
end

# ---------------------------------------------------------------- mass, moment of inertia and their kernels (exact)
function massMoI(m; n=2000)
    M = 0.0; I = 0.0
    for q in 0:n-1
        r = MARS_R * (q + 0.5) / n; dr = MARS_R / n * 1000; ρ = prop(m, r, :rho) * 1000; rr = r * 1000
        M += 4π * rr^2 * ρ * dr; I += 8 / 3 * π * rr^4 * ρ * dr
    end
    (M=M, moi=I / (M * (MARS_R * 1000)^2))
end
"δM/M and δ(C/MR²) per unit δln ρ, in nb radial bins (r = bin centres, km)."
function geoKernels(m, nb)
    g = massMoI(m); Rm = MARS_R * 1000; r = Float64[]; KM = Float64[]; KI = Float64[]
    for b in 0:nb-1
        ra, rb = MARS_R * b / nb, MARS_R * (b + 1) / nb; push!(r, (ra + rb) / 2); dM = 0.0; dI = 0.0
        for q in 0:19
            rr = (ra + (rb - ra) * (q + 0.5) / 20) * 1000; ρ = prop(m, rr / 1000, :rho) * 1000; dr = (rb - ra) * 1000 / 20
            dM += 4π * rr^2 * ρ * dr; dI += 8 / 3 * π * rr^4 * ρ * dr
        end
        push!(KM, dM / g.M); push!(KI, dI / (g.M * Rm^2) - g.moi * dM / g.M)
    end
    (r=r, KM=KM, KI=KI)
end

# ---------------------------------------------------------------- rays in constant-velocity shells
struct Shell; r1::Float64; r2::Float64; vp::Float64; vs::Float64; k::Symbol; end
function shells(m)
    b = bounds(m); out = Shell[]
    for k in LAYERS
        t, u = b[k]; t - u < 1e-6 && continue
        dz = k == :crust ? 4 : 12; n = max(1, ceil(Int, (t - u) / dz))
        for q in 0:n-1
            r1 = t - (t - u) * q / n; r2 = t - (t - u) * (q + 1) / n; rm = (r1 + r2) / 2
            push!(out, Shell(r1, max(r2, 0), prop(m, rm, :vp), prop(m, rm, :vs), k))
        end
    end
    out
end
fluidTop(m) = m.hm > 0 ? bounds(m)[:molten][1] : m.rc
WP(s) = s.vp; WS(s) = s.vs
"One leg from rFrom downward with ray parameter p (s/rad); stops at rStop or turns. Optional per-shell time accumulator."
function leg(sh, p, rFrom, rStop, w; acc=nothing, mult=1.0)
    d = 0.0; t = 0.0
    for (q, s) in enumerate(sh)
        s.r2 >= rFrom && continue
        s.r1 <= rStop + 1e-9 && break
        r1 = min(s.r1, rFrom); r2 = max(s.r2, rStop); v = w(s); v > 0 || return nothing
        b = p * v; b >= r1 && return (d=d, t=t, turned=true)
        a1 = acos(b / r1); c1 = sqrt(r1^2 - b^2)
        if b > r2
            d += a1; t += c1 / v; acc === nothing || (acc[q] += mult * c1 / v); return (d=d, t=t, turned=true)
        end
        d += a1 - acos(b / r2); dt = (c1 - sqrt(r2^2 - b^2)) / v; t += dt; acc === nothing || (acc[q] += mult * dt)
    end
    (d=d, t=t, turned=false)
end
function phaseDT(sh, m, ph, p, rs; acc=nothing)
    rf = fluidTop(m); mw = ph[1] == 'P' ? WP : WS; mult = ph in ("PP", "SS") ? 3.0 : 1.0
    function dir(rFrom, k)
        if ph in ("P", "S", "PP", "SS")
            a = leg(sh, p, rFrom, rf, mw; acc, mult=k); (a === nothing || !a.turned) && return nothing; return a
        elseif ph in ("PcP", "ScS")
            a = leg(sh, p, rFrom, rf, mw; acc, mult=k); (a === nothing || a.turned) && return nothing; return a
        end
        a = leg(sh, p, rFrom, rf, mw; acc, mult=k); (a === nothing || a.turned) && return nothing
        c = leg(sh, p, rf, 0.0, WP; acc, mult=k); (c === nothing || !c.turned) && return nothing
        (d=a.d + c.d, t=a.t + c.t)
    end
    A = dir(rs, 1.0); A === nothing && return nothing
    B = dir(MARS_R, mult); B === nothing && return nothing
    (d=A.d + mult * B.d, t=A.t + mult * B.t)
end
function phaseTable(m, ph, rs, sh=shells(m))
    w = ph[1] == 'P' ? :vp : :vs; vtop = prop(m, rs - 0.01, w); vsurf = prop(m, MARS_R - 0.01, w)
    pmax = min(rs / vtop, MARS_R / vsurf) * 0.99999
    [(p = pmax * (q / 500)^1.3; x = phaseDT(sh, m, ph, p, rs); x === nothing ? nothing : (p, x.d, x.t)) for q in 1:500]
end
"Arrivals of every phase at distance D (rad) from a source at `depth` km: [(ph, t, p)], exact Δ(p) = D by bisection."
function arrivals(m, D, depth; phases=PHASES)
    sh = shells(m); rs = MARS_R - depth; out = Tuple{String,Float64,Float64}[]
    for ph in phases
        tb = phaseTable(m, ph, rs, sh)
        for q in 2:length(tb)
            (a = tb[q-1]) === nothing && continue; (b = tb[q]) === nothing && continue
            for DD in (D, 2π - D)
                ((a[2] - DD) * (b[2] - DD) <= 0 && a[2] != b[2]) || continue
                pa, pb, da = a[1], b[1], a[2] - DD; f = (DD - a[2]) / (b[2] - a[2]); p = a[1] + f * (b[1] - a[1]); t = a[3] + f * (b[3] - a[3])
                for _ in 1:40
                    pm = (pa + pb) / 2; x = phaseDT(sh, m, ph, pm, rs); x === nothing && break
                    dm = x.d - DD; p, t = pm, x.t; abs(dm) < 1e-10 && break
                    (dm < 0) == (da < 0) ? (pa = pm; da = dm) : (pb = pm)
                end
                push!(out, (ph, t, p))
            end
        end
    end
    sort!(out; by=x -> x[2]); keep = Tuple{String,Float64,Float64}[]
    for a in out; any(k -> k[1] == a[1] && abs(k[2] - a[2]) < 2, keep) || push!(keep, a); end
    keep
end
"Time spent by a phase in each shell: ∂T/∂ln v_k = −t_k (Fermat: the ray does not move to first order)."
function shellTimes(m, ph, p, depth)
    sh = shells(m); acc = zeros(length(sh)); phaseDT(sh, m, ph, p, MARS_R - depth; acc); (sh=sh, t=acc)
end

# ---------------------------------------------------------------- neutrinos: three flavours, constant-density segments
# Same physics and parameters as the web lab (flexOPT.jl Neurthino, set_oscillation_parameters(:normal)).
const OSC = (th12=0.589, th13=0.150, th23=0.756, dcp=3.700, dm21=7.537e-5, dm32=2.511e-3)
const G_F = 8.961877245622253e-38; const N_A = 6.022e23; const KMPH = 1000 / 1.97327e-7   # phase per (eV·km)
function pmns(anti)
    s12, c12, s13, c13, s23, c23 = sin(OSC.th12), cos(OSC.th12), sin(OSC.th13), cos(OSC.th13), sin(OSC.th23), cos(OSC.th23)
    e = cis(anti ? OSC.dcp : -OSC.dcp)   # e^{-iδ} (δ → −δ for antineutrinos)
    ComplexF64[c12*c13 s12*c13 s13*e;
        -s12*c23-c12*s23*s13*conj(e) c12*c23-s12*s23*s13*conj(e) s23*c13;
        s12*s23-c12*c23*s13*conj(e) -c12*s23-s12*c23*s13*conj(e) c23*c13]
end
const HVAC = Dict(a => (U = pmns(a); U * Diagonal([0, OSC.dm21, OSC.dm21 + OSC.dm32]) * U') for a in (false, true))
evolve(E, ρYe, L, anti) = exp(-im * KMPH * L * (HVAC[anti] ./ (2E * 1e9) + Diagonal([(anti ? -1 : 1) * √2 * G_F * N_A * ρYe, 0, 0])))
"Chord through the planet for direction cos z < 0: segments (length km, ρ·Z/A, ρ, r), from the source to the detector."
function segments(m, cz; maxLen=600)
    cz >= 0 && return NTuple{4,Float64}[]
    Ltot = -2MARS_R * cz; b = bounds(m); cuts = [0.0, Ltot]
    for k in LAYERS
        rb = b[k][2]; rb <= 0 && continue; disc = MARS_R^2 * cz^2 - MARS_R^2 + rb^2
        disc > 0 && for x in (-MARS_R * cz - sqrt(disc), -MARS_R * cz + sqrt(disc)); 0 < x < Ltot && push!(cuts, x); end
    end
    sort!(cuts); seg = NTuple{4,Float64}[]
    for q in 1:length(cuts)-1
        a, c = cuts[q], cuts[q+1]; c - a < 1e-6 && continue; ns = max(1, ceil(Int, (c - a) / maxLen))
        for u in 0:ns-1
            x = a + (c - a) * (u + 0.5) / ns; r = sqrt(MARS_R^2 + x^2 + 2MARS_R * x * cz)
            push!(seg, ((c - a) / ns, prop(m, r, :rho) * prop(m, r, :zoa), prop(m, r, :rho), r))
        end
    end
    reverse(seg)
end
function probs(E, anti, seg)
    S = Matrix{ComplexF64}(I, 3, 3)
    for (L, ry) in seg; S = evolve(E, ry, L, anti) * S; end
    abs2.(S)          # P[β, α]: from α to β
end
sigmaCC(E) = 0.68e-38 * E * (1 + E / 3.8e4)^(-0.637)
"Rates (νμ-like, νe-like) of one bin, unnormalised: flux ∝ E^−3.7 (Φμ = 2Φe, ν̄ = 0.8ν), σ ∝ E (ν̄: ½), perfect detector."
function binRates(seg, e1, e2; sub=6)
    sm = 0.0; se = 0.0; X = sum((q[1] * 1e5 * q[3] for q in seg); init=0.0)
    for s in 0:sub-1
        E = e1 * (e2 / e1)^((s + 0.5) / sub); w = E^-3.7 * sigmaCC(E) * E * log(e2 / e1) / sub; surv = exp(-sigmaCC(E) * N_A * X)
        for anti in (false, true)
            f = anti ? 0.4 : 1.0; P = E > 300 ? Matrix(1.0I, 3, 3) : probs(E, anti, seg)
            sm += w * f * surv * (P[2, 1] + 2P[2, 2]); se += w * f * surv * (P[1, 1] + 2P[1, 2])
        end
    end
    sm, se
end
"Expected counts on a grid (cz bin centres `czs`, energy edges `eb`), normalised so that the no-oscillation total is `exposure`."
function nuExpected(m, czs, eb, exposure)
    nc, ne = length(czs), length(eb) - 1; mu = zeros(nc, ne); el = zeros(nc, ne); mu0 = zeros(nc, ne); el0 = zeros(nc, ne)
    for (c, cz) in enumerate(czs)
        seg = segments(m, cz)
        for e in 1:ne
            mu[c, e], el[c, e] = binRates(seg, eb[e], eb[e+1]); mu0[c, e], el0[c, e] = binRates(NTuple{4,Float64}[], eb[e], eb[e+1])
        end
    end
    k = exposure / (sum(mu0) + sum(el0)); (mu=mu .* k, el=el .* k, mu0=mu0 .* k, el0=el0 .* k)
end
"δN/N of one bin per unit δln(ρ·Z/A) in nb radial bins (finite differences on the slices of the chord)."
function nuKernel(m, cz, e1, e2, nb; flavour=:mu, h=0.03)
    seg = segments(m, cz; maxLen=40); k = flavour == :e ? 2 : 1; N0 = binRates(seg, e1, e2)[k]; r = Float64[]; K = Float64[]
    for b in 0:nb-1
        ra, rb = MARS_R * b / nb, MARS_R * (b + 1) / nb; push!(r, (ra + rb) / 2)
        any(q -> ra <= q[4] < rb, seg) || (push!(K, 0.0); continue)
        s2 = [ra <= q[4] < rb ? (q[1], q[2] * (1 + h), q[3], q[4]) : q for q in seg]
        push!(K, (binRates(s2, e1, e2)[k] - N0) / (N0 * h))
    end
    (r=r, K=K)
end

# ---------------------------------------------------------------- full waveforms: SH and P-SV in a polar slice (same scheme as lab-mars-fd.js)
"""
    fdRun(m; dr=12, T0=40, tmax=1500, depth=30, rin=0.3MARS_R, dtRec=1.0, nsnap=12)

Velocity-stress, 2nd order, staggered in (r, θ), θ ∈ [0, π] with mirror lines (source on the axis), vacuum free surface,
sponge below r_in. Returns surface records Z (= v_r), R (= v_θ), T (= v_y) for every θ node, decimated to ~dtRec, and
snapshots. Times are those of the sphere; amplitudes are those of a line source (2-D).
"""
# src: P-SV moments on the axis (the mirror allows only Mrr and Mθθ): :mrr Mrr = 1 (P everywhere, SV ∝ sin 2i), :exp explosion
# (P only), :dc Mrr = 1, Mθθ = −1 (P node near 45°); SH: Mry. As the web lab's lab-mars-fd.js.
function fdRun(m; dr=12.0, T0=40.0, tmax=1500.0, depth=30.0, rin=0.3MARS_R, dtRec=1.0, nsnap=12, src=:mrr)
    R = MARS_R; air = 2
    nr = ceil(Int, (R - rin) / dr) + 1 + air; nth = round(Int, π * R / dr) + 1; dth = π / (nth - 1)
    rI(i) = R - (i - 1 - air) * dr                         # 1-based rows
    lam = zeros(nr); mu = zeros(nr); rho = zeros(nr); vmax = 0.0
    for i in 1:nr
        r = rI(i); if i <= air; rho[i] = prop(m, R - 0.01, :rho); continue; end
        vp, vs, d = prop(m, r, :vp), prop(m, r, :vs), prop(m, r, :rho); rho[i] = d; mu[i] = d * vs^2; lam[i] = d * vp^2 - 2mu[i]; vmax = max(vmax, vp)
    end
    rhoH = [i < nr ? (rho[i] + rho[i+1]) / 2 : rho[i] for i in 1:nr]
    muH = [i < nr && mu[i] > 0 && mu[i+1] > 0 ? 2 / (1 / mu[i] + 1 / mu[i+1]) : 0.0 for i in 1:nr]
    dt = Inf; for i in air+1:nr; r = max(rI(i), 1); h = 1 / sqrt(1 / dr^2 + 1 / (r * dth)^2); vp = sqrt((lam[i] + 2mu[i]) / rho[i]); dt = min(dt, 0.9h / (vp > 0 ? vp : vmax)); end
    nt = ceil(Int, tmax / dt)
    vr = zeros(Float32, nr, nth); vt = zeros(Float32, nr, nth); srr = zeros(Float32, nr, nth); stt = zeros(Float32, nr, nth); srt = zeros(Float32, nr, nth)
    vy = zeros(Float32, nr, nth); sry = zeros(Float32, nr, nth); sty = zeros(Float32, nr, nth)
    nsp = min(25, nr ÷ 4); damp = ones(Float32, nr); for q in 0:nsp-1; x = (nsp - q) / nsp; damp[nr-q] = exp(-0.3x^2); end
    is = air + 1 + round(Int, depth / dr); t0 = 1.2T0
    dec = max(1, round(Int, dtRec / dt)); nrec = nt ÷ dec; ir = air + 1
    recZ = zeros(Float32, nrec, nth); recR = zeros(Float32, nrec, nth); recT = zeros(Float32, nrec, nth)
    snapEvery = nsnap > 0 ? nt ÷ nsnap : 0
    ms = Dict(:mrr => (1.0f0, 0.0f0), :exp => (1.0f0, 1.0f0), :dc => (1.0f0, -1.0f0))[src]
    snaps = _fdMarch!(vr, vt, srr, stt, srt, vy, sry, sty, recZ, recR, recT, lam, mu, rhoH, rho, muH, damp,
        Float64(R), Float64(dr), Float64(dth), Float64(dt), air, nr, nth, nt, is, Float64(t0), Float64(T0), dec, nrec, ir, snapEvery, ms)
    (nth=nth, dth=dth, nrec=nrec, dtRec=dec * dt, dt=dt, nt=nt, nr=nr, dr=dr, recZ=recZ, recR=recR, recT=recT, snaps=snaps, t0=t0, air=air)
end

# the time march, behind a function barrier (concrete argument types, no captured variables)
function _fdMarch!(vr, vt, srr, stt, srt, vy, sry, sty, recZ, recR, recT, lam, mu, rhoH, rho, muH, damp,
        R::Float64, dr::Float64, dth::Float64, dt::Float64, air::Int, nr::Int, nth::Int, nt::Int, is::Int, t0::Float64, T0::Float64, dec::Int, nrec::Int, ir::Int, snapEvery::Int, ms::Tuple{Float32,Float32}=(1.0f0, -1.0f0))
    rI(i) = R - (i - 1 - air) * dr
    stf(t) = (t - t0) * exp(-(π * (t - t0) / T0)^2)        # moment rate: far-field velocity is a Ricker centred on the arrival
    snaps = NamedTuple{(:t, :psv, :sh, :div, :curl),Tuple{Float64,Matrix{Float32},Matrix{Float32},Matrix{Float32},Matrix{Float32}}}[]
    @inbounds for n in 0:nt-1
        for j in 1:nth, i in 1:nr-1                        # vr at (i+½, j)
            r = rI(i) - dr / 2; ir2 = 1 / max(r, 1)
            sm = j > 1 ? srt[i, j-1] : -srt[i, j]; sp = j < nth ? srt[i, j] : -srt[i, j-1]
            vr[i, j] = damp[i] * (vr[i, j] + dt / rhoH[i] * ((srr[i, j] - srr[i+1, j]) / dr + ir2 * (sp - sm) / dth + ir2 * (srr[i, j] + srr[i+1, j] - stt[i, j] - stt[i+1, j]) / 2))
        end
        for j in 1:nth, i in 2:nr-1
            r = rI(i); ir2 = 1 / max(r, 1); b = 1 / rho[i]
            if j < nth                                       # vθ at (i, j+½)
                vt[i, j] = damp[i] * (vt[i, j] + dt * b * ((srt[i-1, j] - srt[i, j]) / dr + ir2 * (stt[i, j+1] - stt[i, j]) / dth + ir2 * (srt[i-1, j] + srt[i, j])))
            end
            tm = j > 1 ? sty[i, j-1] : -sty[i, j]; tp = j < nth ? sty[i, j] : -sty[i, j-1]   # vy at (i, j)
            vy[i, j] = damp[i] * (vy[i, j] + dt * b * ((sry[i-1, j] - sry[i, j]) / dr + ir2 * (tp - tm) / dth + ir2 * (sry[i-1, j] + sry[i, j]) / 2))
        end
        for j in 1:nth, i in 2:nr-1                        # σrr, σθθ at (i, j)
            r = rI(i); ir2 = 1 / max(r, 1); L = lam[i]; L2 = L + 2mu[i]
            vtm = j > 1 ? vt[i, j-1] : -vt[i, j]; vtp = j < nth ? vt[i, j] : -vt[i, j-1]
            drv = (vr[i-1, j] - vr[i, j]) / dr; hoop = ir2 * ((vtp - vtm) / dth + (vr[i-1, j] + vr[i, j]) / 2)
            srr[i, j] = damp[i] * (srr[i, j] + dt * (L2 * drv + L * hoop)); stt[i, j] = damp[i] * (stt[i, j] + dt * (L * drv + L2 * hoop))
        end
        for j in 1:nth, i in 1:nr-1                        # σrθ at (i+½, j+½), σry at (i+½, j)
            M = muH[i]; if M == 0; srt[i, j] = 0; sry[i, j] = 0; continue; end
            r = rI(i) - dr / 2; ir2 = 1 / max(r, 1)
            j < nth && (srt[i, j] = damp[i] * (srt[i, j] + dt * M * (ir2 * (vr[i, j+1] - vr[i, j]) / dth + (vt[i, j] - vt[i+1, j]) / dr - ir2 * (vt[i, j] + vt[i+1, j]) / 2)))
            sry[i, j] = damp[i] * (sry[i, j] + dt * M * (vy[i, j] - vy[i+1, j]) / dr)
        end
        for j in 1:nth-1, i in 2:nr-1                      # σθy at (i, j+½)
            mu[i] > 0 && (sty[i, j] = damp[i] * (sty[i, j] + dt * mu[i] / max(rI(i), 1) * (vy[i, j+1] - vy[i, j]) / dth))
        end
        s = Float32(stf((n + 0.5) * dt) * dt / dr^2)          # source on the axis: ms = (Mrr, Mθθ) (P-SV), Mry (SH)
        srr[is, 1] += ms[1] * s; stt[is, 1] += ms[2] * s; sry[is, 1] += s; sry[is-1, 1] += s
        if n % dec == 0 && n ÷ dec < nrec
            k = n ÷ dec + 1
            for j in 1:nth; recZ[k, j] = (vr[ir, j] + vr[ir-1, j]) / 2; recR[k, j] = j < nth ? vt[ir, j] : 0; recT[k, j] = vy[ir, j]; end
        end
        if snapEvery > 0 && n % snapEvery == 0 && n > 0
            # P and S parts of the P-SV field: V_P·div v and V_S·rot v (both ≈ ω × amplitude for a plane wave, so comparable)
            ii = 1:3:nr; jj = 1:3:nth; dv = zeros(Float32, length(ii), length(jj)); cu = zeros(Float32, length(ii), length(jj))
            for (p, i) in enumerate(ii), (q, j) in enumerate(jj)
                (i < 2 || i > nr - 1 || j > nth - 1) && continue
                r = max(rI(i), 1.0); vtm = j > 1 ? vt[i, j-1] : -vt[i, j]
                dv[p, q] = sqrt((lam[i] + 2mu[i]) / rho[i]) * ((vr[i-1, j] - vr[i, j]) / dr + ((vt[i, j] - vtm) / dth + (vr[i-1, j] + vr[i, j]) / 2) / r)
                rh = r - dr / 2; cu[p, q] = sqrt(mu[i] / rho[i]) * ((vr[i, j+1] - vr[i, j]) / dth / rh - (vt[i, j] - vt[i+1, j]) / dr - (vt[i, j] + vt[i+1, j]) / 2 / rh)
            end
            push!(snaps, (t=n * dt, psv=hypot.(vr[ii, jj], vt[ii, jj]), sh=vy[ii, jj], div=dv, curl=cu))
        end
    end
    snaps
end
