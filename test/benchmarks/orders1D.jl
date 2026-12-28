# 1-D Poisson and SH wave equation (frequency domain): error of the solution on 32 and 64 points.
# Theory: FD3 order 2; OPT3 order 4 (homogeneous), at least 2 (heterogeneous); OPT5mix order 6.
let theory = Dict(("FD3", "homogeneous") => 2, ("FD3", "sameWave") => 2, ("OPT3", "homogeneous") => 4, ("OPT3", "sameWave") => 2,
        ("OPT5mix", "homogeneous") => 6, ("OPT5mix", "sameWave") => 6)
    for equation in ("1DpoissonHetero", "1DsismoFreqHetero"), scheme in ("FD3", "OPT3", "OPT5mix")
        ops = Dict(n => operator(equation, scheme, 2π / n) for n in (32, 64))
        for medium in ("homogeneous", "sameWave")
            e = Dict(n => solutionError1D(equation, ops[n], medium, n) for n in (32, 64))
            name = "$equation $scheme $medium"
            check(name * " n=64", e[64])
            checkOrder(name, order(e[32], e[64]), theory[(scheme, medium)])
        end
    end
end
