# dev/giacOPT/equations.jl: the src gallery entries used in cases.jl, rewritten in flux
# form (paper eq. 10) for GiacOPT. L_j u = Σ_s ∂_s Φ_js + R_j.
# The homogeneous cases are written as in src (strong form, W not differentiated);
# for an interior node and polynomial reconstructions the two forms coincide.

const X = ["x"]; const XT = ["x", "t"]; const XYT = ["x", "y", "t"]

const EQUATIONS = Dict{String,FluxPDE}(
    # ρ ω² u + μ u'' (GT95)
    "1DsismoFreqHomo" => FluxPDE(coords=X, fields=["u"],
        materials=["rho" => String[], "mu" => String[], "omega" => String[]],
        flux=[["0"]], rem=["rho*omega^2*u(x) + mu*diff(u(x),x,2)"],
        sources=["f"], force=["f(x)"]),
    # ρ ∂t² u - ∂x(μ ∂x u) (GT98)
    "1DsismoTimeHomo" => FluxPDE(coords=XT, fields=["u"],
        materials=["rho" => String[], "mu" => String[]],
        flux=[["-mu*diff(u(x,t),x)"]], rem=["rho*diff(u(x,t),t,2)"],
        sources=["f"], force=["f(x,t)"]),
    # ∂t² u - v² (∂x² u + ∂y² u) (TG2000)
    "2DacousticHomoTime" => FluxPDE(coords=XYT, fields=["u"],
        materials=["v" => String[]],
        flux=[["0", "0"]], rem=["diff(u(x,y,t),t,2) - v^2*(diff(u(x,y,t),x,2) + diff(u(x,y,t),y,2))"],
        sources=["f"], force=["f(x,y,t)"]),
    # ∂x(κ ∂x T) = f
    "1DpoissonHetero" => FluxPDE(coords=X, fields=["T"],
        materials=["kappa" => ["x"]],
        flux=[["kappa*diff(T(x),x)"]], rem=["0"],
        sources=["f"], force=["f(x)"]),
    # ρ ω² u + ∂x(μ ∂x u)
    "1DsismoFreqHetero" => FluxPDE(coords=X, fields=["u"],
        materials=["rho" => ["x"], "mu" => ["x"], "omega" => String[]],
        flux=[["mu*diff(u(x),x)"]], rem=["rho*omega^2*u(x)"],
        sources=["f"], force=["f(x)"]),
    # ρ ∂t² u - ∂x(μ ∂x u)
    "1DsismoTime" => FluxPDE(coords=XT, fields=["u"],
        materials=["rho" => ["x"], "mu" => ["x"]],
        flux=[["-mu*diff(u(x,t),x)"]], rem=["rho*diff(u(x,t),t,2)"],
        sources=["f"], force=["f(x,t)"]),
    # 2-D P-SV, plane strain: ρ ∂t² u_i - ∂_j σ_ij (y is the vertical coordinate)
    "2DsismoTimeIsoHeteroSingleForceExplicit" => FluxPDE(coords=XYT, fields=["ux", "uz"],
        materials=["rho" => ["x", "y"], "lam" => ["x", "y"], "mu" => ["x", "y"]],
        flux=[["-((lam+2*mu)*diff(ux(x,y,t),x) + lam*diff(uz(x,y,t),y))",
               "-(mu*(diff(ux(x,y,t),y) + diff(uz(x,y,t),x)))"],
              ["-(mu*(diff(ux(x,y,t),y) + diff(uz(x,y,t),x)))",
               "-(lam*diff(ux(x,y,t),x) + (lam+2*mu)*diff(uz(x,y,t),y))"]],
        rem=["rho*diff(ux(x,y,t),t,2)", "rho*diff(uz(x,y,t),t,2)"],
        sources=["fx", "fz"], force=["fx(x,y,t)", "fz(x,y,t)"]),
)
