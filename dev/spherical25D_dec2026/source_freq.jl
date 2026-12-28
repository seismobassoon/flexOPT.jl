# dev/spherical25D_dec2026/source_freq.jl -- point moment source on the axis: 2.5-D (PREM Q) against flexOPT 1-D at a few
# frequencies, one Cartesian part at a time (21 Dec 2026). present = momentRHS25DPoint (Dirac at s = ½, rescaled),
# regular = momentRHS25DRegular (exact M:∇w at s = 0 on the regular field). L2 and complex amplitude over the stations
# 30–150° (raw displacement spectra, nothing fitted).   SPH25_M, SPH25_DX, SPH25_FMHZ
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl")); include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using LinearAlgebra, SparseArrays, Printf, JLD2
m = parse(Int, get(ENV, "SPH25_M", "0")); dx = parse(Float64, get(ENV, "SPH25_DX", "25")) * 1e3
fs = parse.(Float64, split(get(ENV, "SPH25_FMHZ", "4,7,10,13,16,20"), ",")) .* 1e-3
refs = JLD2.load(joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026", "ref1D_mt_d590_parts_OPT5_Q_f0.05_dth5.0_phi30.0.jld2"))
Rp = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3; rs = Rp - 590e3
coreBC = Symbol(get(ENV, "SPH25_CORE", "hat"))
# SPH25_AXIS = signed | fold (lib/axisRows.jl) | mirror (lib/axisMirror.jl) (both need SPH25_CORE=bm); SPH25_AXTRIAL = row | cell
axisBC = Symbol(get(ENV, "SPH25_AXIS", "signed")); axTrial = Symbol(get(ENV, "SPH25_AXTRIAL", "row"))
sys = build25D(m; dx = dx, pts = 5, aniso = true, anelastic = true, fit = flexOPT.GhostFit(band = 5), momentOp = true, core = coreBC, axis = axisBC, axisTrial = axTrial)
parts = m == 0 ? (("Mzz", (0., 0., 1., 0., 0., 0.)), ("Mh", (1., 1., 0., 0., 0., 0.))) : m == 1 ? (("Mxz", (0., 0., 0., 1., 0., 0.)),) : (("Md", (1., -1., 0., 0., 0., 0.)),)
# with axis = fold the source may sit on the nearest nodes: near = M:∇w on the columns ½ … 5/2, hat = of the test functions
srcs = axisBC === :mirror ? ("regular" => momentRHS25DRegular, "mirror" => momentRHS25DMirror) : axisBC === :fold ? ("regular" => momentRHS25DRegular, "near" => momentRHS25DNear, "hat" => momentRHS25DHat) : ("regular" => momentRHS25DRegular,)
B = Dict(q => Tuple(n => f(sys, M, rs) .* 1e18 for (n, f) in srcs) for (q, M) in parts)
KQp = blockdiag(sys.KQ, spzeros(sys.Nf, sys.Nf)); aDSM(ω) = 2 * log(ω / (2π)) / π + im
for f in fs
    ref = refs[parts[1][1]]; k = argmin(abs.(ref.ω .- 2π * f)); ωc = ref.ω[k] - im * ref.ωI; F = lu(matrix25D(sys, ωc) .+ aDSM(ωc) .* KQp)
    for (q, _) in parts, (nm, b) in B[q]
        nm = nm * "-" * string(coreBC) * (axisBC === :signed ? "" : "-" * string(axisBC))
        o = surfaceU25D(sys, F \ complex.(b), ref.θdeg) ; r = refs[q]; sel = 30 .<= ref.θdeg .<= 150
        @printf("SRC m %d dx %.1f %5.1f mHz %-4s %-16s", m, dx / 1e3, 1e3f, q, nm)
        for (c, key) in enumerate((:ur, :uθ, :uφ))
            m == 0 && c == 3 && continue
            a = (c == 3 ? sin(m * π / 6) : cos(m * π / 6)); x = a .* o[c][sel] ./ 1e3; y = getfield(r, key)[k, sel]
            z = dot(y, x) / dot(y, y); @printf(" | %s L2 %.3f amp %.3f %+5.1f°", key, norm(x - y) / norm(y), abs(z), rad2deg(angle(z)))
        end
        println(); flush(stdout)
    end
end
