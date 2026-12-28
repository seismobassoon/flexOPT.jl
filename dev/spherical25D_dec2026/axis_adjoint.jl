# dev/spherical25D_dec2026/axis_adjoint.jl -- what the discrete operator does to a source on the axis (21 Dec 2026)
# For a receiver functional g (surface u_r, u_θ or u_φ at 40°, 70°), solve A(ω)ᵀ w = g: any source b gives the synthetic
# b·w. Where the rows are consistent, the nodal values of w sample a smooth regular field W, and an exact point source is
# M:∇W(0, z_s) (Nissen-Meyer et al. 2007: no spreading, U/s by its limit). Printed: (1) w on the first columns / the smooth
# field fitted on s = 3.5 … 8.5 with the exact parity of order m; (2) for each moment part, b·w / M:∇W for the present
# source (Dirac at s = ½, rescaled) and for the exact M:∇ of the hat test functions, without any rescaling.
#   SPH25_M (0), SPH25_DX (25), SPH25_FMHZ (10)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl")); include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using LinearAlgebra, SparseArrays, Printf
m = parse(Int, get(ENV, "SPH25_M", "0")); dx = parse(Float64, get(ENV, "SPH25_DX", "25")) * 1e3
f0s = parse.(Float64, split(get(ENV, "SPH25_FMHZ", "10"), ",")) .* 1e-3
Rp = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3; rs = Rp - 590e3; zc = rs / dx
axisBC = Symbol(get(ENV, "SPH25_AXIS", "signed"))      # signed | fold | mirror (the last two need SPH25_CORE=bm)
sys = build25D(m; dx = dx, pts = 5, aniso = true, fit = flexOPT.GhostFit(band = 5), momentOp = true,
               core = Symbol(get(ENV, "SPH25_CORE", "hat")), axis = axisBC, axisTrial = Symbol(get(ENV, "SPH25_AXTRIAL", "row")))
Np = sys.Np; LI = LinearIndices(sys.shape); iR = findfirst(==(0.5), sys.sC); kz = searchsortedlast(sys.zC, zc)
c0 = 1 / (sys.ρ0 * sys.v0^2 * dx^3) / 2π
function recv(θ, comp)
    sP = Rp * sind(θ) / dx; zP = Rp * cosd(θ) / dx; i = searchsortedlast(sys.sC, sP); k = searchsortedlast(sys.zC, zP)
    a = sP - sys.sC[i]; b = zP - sys.zC[k]; g = zeros(3Np)
    A = comp == :ur ? (sind(θ), 0, cosd(θ)) : comp == :uθ ? (cosd(θ), 0, -sind(θ)) : (0, 1, 0)
    for (ii, kk, w) in ((i, k, (1-a)*(1-b)), (i+1, k, a*(1-b)), (i, k+1, (1-a)*b), (i+1, k+1, a*b)), fl in 1:3
        g[LI[ii, kk] + (fl - 1) * Np] += w * A[fl]
    end
    ComplexF64.(vcat(sys.EE' * g, zeros(sys.Nf)))
end
# regular fields near the axis: m = 0: U_s ~ s p(s²,z), U_φ = 0, U_z ~ p; m = 1: U_s = P + s²q, U_φ = −P + s²q', U_z ~ s p;
# m = 2: U_s = s P + s³q, U_φ = −s P + s³q', U_z ~ s² p. One LS fit per field, P shared.
pw(z) = [z^j for j in 0:4]
function smooth(W)
    rows = Vector{Vector{Float64}}(); d = ComplexF64[]; nP = 5
    for i in iR+3:iR+8, k in kz-5:kz+6
        s = sys.sC[i]; z = sys.zC[k] - zc; p = pw(z); o = zeros(nP)
        # columns: P, q1(s²), q1(s⁴), q2(s²), q2(s⁴), Z, Z(s²), Z(s⁴)
        l = m == 1 ? 1.0 : s; sφ = m == 0 ? 0.0 : -1.0
        push!(rows, vcat(l .* p, l*s^2 .* p, l*s^4 .* p, o, o, o, o, o)); push!(d, W[LI[i, k]])
        push!(rows, vcat(sφ*l .* p, o, o, l*s^2 .* p, l*s^4 .* p, o, o, o)); push!(d, W[LI[i, k]+Np])
        zf = s^m; push!(rows, vcat(o, o, o, o, o, zf .* p, zf*s^2 .* p, zf*s^4 .* p)); push!(d, W[LI[i, k]+2Np])
    end
    A = permutedims(reduce(hcat, rows)); c = pinv(A; rtol = 1e-12) * d
    ev(s, z) = (p = pw(z); l = m == 1 ? 1.0 : s; sφ = m == 0 ? 0.0 : -1.0; q(j) = sum(c[(j-1)*nP+1:j*nP] .* p);
        (l*(q(1) + s^2*q(2) + s^4*q(3)), sφ*l*q(1) + l*(s^2*q(4) + s^4*q(5)), s^m*(q(6) + s^2*q(7) + s^4*q(8))))
    (c = c, ev = ev, res = norm(A * c - d) / norm(d))
end
hatRHS(q) = begin   # exact M:∇ of the folded hat test functions at (0, zc): value on the axis from the two mirror hats
    a = zc - sys.zC[kz]; r = zeros(3Np); H = (1 - a, a); dH = (-1.0, 1.0)
    for (n, k) in enumerate((kz, kz + 1))
        l = LI[iR, k]          # folded hats on 0 < s < ½: odd → 2s, even → 1 (nodal value 1 at s = ½)
        if q == "Mzz"; r[l+2Np] += dH[n]
        elseif q == "Mh"; r[l] += 2 * 2 * H[n]                       # ∂s U_s + U_s/s, each slope 2
        elseif q == "Mxz"; r[l] += 2 * 0.5dH[n]; r[l+Np] -= 2 * 0.5dH[n]; r[l+2Np] += 2 * 2H[n]    # P = (U_s − U_φ)/2
        elseif q == "Md"; r[l] += 2 * 2 * 0.5 * 2H[n]; r[l+Np] -= 2 * 2 * 0.5 * 2H[n]; end
    end
    c0 .* (sys.EE' * (Diagonal(repeat(vec(Float64[s > 0 for s in sys.sC, _ in sys.zC]), 3)) * r))
end
parts = m == 0 ? (("Mzz", (0., 0., 1., 0., 0., 0.)), ("Mh", (1., 1., 0., 0., 0., 0.))) : m == 1 ? (("Mxz", (0., 0., 0., 1., 0., 0.)),) : (("Md", (1., -1., 0., 0., 0., 0.)),)
B = Dict(q => ((axisBC === :mirror ? momentRHS25DMirror : axisBC === :fold ? momentRHS25DNear : momentRHS25DPoint)(sys, M, rs)[1:3sys.Ns], hatRHS(q)) for (q, M) in parts)
exact(q, S) = c0 * (q == "Mzz" ? S.c[27] : q == "Mh" ? 2S.c[1] : q == "Mxz" ? 2 * (S.c[2] + S.c[26]) : 4S.c[1])
for f0 in f0s
    F = lu(matrix25D(sys, 2π * f0 - im * 2.8e-3))
    for θ in (40.0, 70.0), comp in (m == 0 ? (:ur, :uθ) : (:ur, :uθ, :uφ))
        w = transpose(F) \ recv(θ, comp); W = sys.EE * w[1:3sys.Ns]; Sm = smooth(W)
        @printf("ADJ m %d dx %.1f f %.0f mHz %s %.0f°: fit res %.1e; ", m, dx/1e3, 1e3f0, comp, θ, Sm.res)
        for (nm, fl) in (("Us", 1), ("Uφ", 2), ("Uz", 3))
            m == 0 && fl == 2 && continue
            print(nm, " ", join([@sprintf("%.3f", abs(sum(W[LI[iR+j, k]+(fl-1)*Np] * conj(Sm.ev(sys.sC[iR+j], sys.zC[k]-zc)[fl]) for k in kz-2:kz+3)) / sum(abs2(Sm.ev(sys.sC[iR+j], sys.zC[k]-zc)[fl]) for k in kz-2:kz+3)) for j in 0:4], " "), "; ")
        end
        println()
        for (q, _) in parts
            e = exact(q, Sm); r1, r2 = sum(B[q][1] .* w[1:3sys.Ns]) / e, sum(B[q][2] .* w[1:3sys.Ns]) / e
            @printf("ADJ    %-4s present/exact %.3f (%+.1f°)   hat M:∇w/exact %.3f (%+.1f°)\n", q, abs(r1), rad2deg(angle(r1)), abs(r2), rad2deg(angle(r2)))
        end
        flush(stdout)
    end
end
