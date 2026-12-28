# 2-D Poisson, acoustic and elastic (P-SV) wave equations: residual of the discrete equation on 16 x 16 points.
# The grid is coarse on purpose (speed), so the values are compared with the reference and not with the theory.
for equation in ("2DpoissonHetero", "2DacousticTime", "2DsismoTimeIsoHeteroForce"), scheme in ("FD3", "OPT3")
    (; time, physics) = PROBLEMS[equation]
    n = 16; h = 2π / n
    op = operator(equation, scheme, h; dt=time ? CFL * h / speed(physics) : nothing)
    for medium in ("homogeneous", "sameWave")
        check("$equation $scheme $medium n=$n", residual(equation, op, medium, n))
    end
end
