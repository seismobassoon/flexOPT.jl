# dev/cmbSGT/checkPrecision.jl   (Claude, 31 Dec 2026)
# Is the error of the compact basis against direct solutions only the single precision of the stored files?
# One frequency; the same double-precision basis is used as it is and rounded to ComplexF32.   julia checkPrecision.jl [f=0.1] [h=2.5]
include(joinpath(@__DIR__, "env.jl"))
f, h = parse.(Float64, length(ARGS) == 2 ? ARGS : ["0.1", "2.5"]); tlen = 2048.0; ωI = log(1e4) / tlen
sys = sgtSystems("PREM", "OPT5", h; nearRows=:clippedFamily); R = sys.psv.R; radii = collect(3480.0:10.0:4480.0); depths = [50.625]
gamma = sourceGammaStencils(only(filter(c -> c.name == "OPT5", shConfigs)); verbose=false); ω = 2π * f; lm = lcutSourceReceiver(sys.model, ω, R - 50.625, 4480.0; ε=1e-8); θ = collect(0.0:2.0:180.0)
kw = (radii=radii, ωs=[ω], ωI=ωI, lmaxOf=_ -> lm, gamma=gamma, T=ComplexF64, verbose=false)
out = Ref{Any}(); computeSGTBasis(sys; depths=depths, sink=(i, x) -> (out[] = x), kw...); x = out[]
b = computeSGTRadial(sys; family=:moment, rs_km=R - depths[1], kw...).rad[1]
disk(rad) = radialToDisk(rad, radii, R, R - depths[1], :moment, θ)[1]
relL2(a, b) = maximum(norm(view(a, ip, :, :) .- view(b, ip, :, :)) / norm(view(b, ip, :, :)) for ip in axes(b, 1))
println("f=$f h=$h l<=$lm  basis double: ", relL2(disk(basisToRadial(x.Q, x.C, 1)), disk(b)), "   basis rounded to single: ",
        relL2(disk(basisToRadial(ComplexF32.(x.Q), ComplexF32.(x.C), 1)), disk(b)), "   direct rounded to single: ", relL2(disk(ComplexF64.(ComplexF32.(b))), disk(b)))
