# Rows of pml.jl without damping (memory = 0) against the rows of the march: random 3-D fields, interior plane, free top, free bottom, cut gap; uniform and graded material.   checkPML.jl
include("layers.jl"); include("layerMarch.jl"); using Random; Random.seed!(2); F, H = marchFunctions("OPT3", Float64; degree=2), halfFunctions(Float64); n = 9; I(x) = Int32(x)
for g in (0.0, 0.03)
    mat(k) = (1.0, 1.3 * exp(g * k), 0.7 * exp(g * k)); m = [mat(k)[v] for v in 1:3, i in 1:n, j in 1:n, k in 1:n][:]; u = randn(3, n, n, n)[:]; gp(k) = (mat(k) .+ mat(k + 1)) ./ 2; col(k) = PlaneMat(repeat(collect(gp(k)), 3n^2), I(3 * (k - 2) * n^2))      # planes k-1..k+1 around the special plane
    for (nm, k) in (("interior", 5), ("free top", 5), ("free bottom", 5), ("cut gap below", 5), ("cut gap above", 5))
        p = I(5 + 4n + (k - 1) * n^2); C = zeros(4, 1, 1, n - 1); for q in 1:n-1; C[1:2, 1, 1, q] .= gp(q)[2:3]; end; R = zeros(4, 1, 1, 1); own = nm != "interior"; kz = nm == "free top" ? 5 : n
        ml, mu_ = PlaneMat(repeat(collect(gp(k - 1)), 3n^2), I(3 * (k - 2) * n^2)), PlaneMat(repeat(collect(gp(k)), 3n^2), I(3 * (k - 2) * n^2)); zr = PlaneMat(zeros(9n^2), I(3 * (k - 2) * n^2)); d = [0.11, 0.05, 0.07, 0.06, 0.09, -0.04]; dd = repeat(d, n^2)
        a = nm == "interior" ? F.fK(u, m, p, I(n), I(n^2)) : planeRow(u, H.Kl, H.Ku, nm == "free bottom" ? zr : ml, nm == "free top" ? zr : mu_, 1.0, p, I(n), I(n^2), dd, dd, I((k - 1) * n^2), (nm == "cut gap below", nm == "cut gap above"))
        nm == "free bottom" && (C[:, :, :, k-1] .= 0); own && nm[1] == 'c' && (R[:, 1, 1, 1] .= 0.5 .* d[[1, 3, 4, 2]]; C[3:4, 1, 1, nm == "cut gap below" ? k - 1 : k] .= d[5:6]); z4 = zeros(3, n, n, n)
        b = pmlRow(u, z4, z4, z4, z4, C, R, I(-3 * (1 + n + n^2)), I(n), I(n^2), I(own && nm[1] == 'c'), I(5), I(5), I(1), I(1), I(k), I(kz), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), false, own, true)
        @printf("gradient %.2f %-14s march %s  pml %s\n", g, nm, join((@sprintf("%9.5f", x) for x in a), " "), join((@sprintf("%9.5f", x) for x in b), " ")); end
end
