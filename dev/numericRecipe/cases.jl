# dev/numericRecipe/cases.jl: recipe parameters of the dev/cutCells runs
const F = flexOPT
base(eq, Δ) = Dict{String,Any}("famousEquationType" => eq, "Δ" => Δ, "orderBtime" => 1, "orderBspace" => 1,
    "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
    "variationalForm" => F.DEFAULT_FORM[], "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
    "recipe_backend" => :cpu)
opt5(p) = (q = copy(p); q["pointsInSpace"] = 5;
    q["fieldItpl"] = merge(p["fieldItpl"], (offsetSpace=2.0,)); q["materItpl"] = merge(p["materItpl"], (offsetSpace=2.0,)); q)
cases = Dict(
    "elastic2D_OPT3" => base("2DsismoTimeIsoHeteroSingleForce", (1.0, 1.0, 1.0)),
    "elastic2D_OPT5" => opt5(base("2DsismoTimeIsoHeteroSingleForce", (1.0, 1.0, 1.0))),
    "elastic3D_OPT3" => base("3DsismoTimeIsoHeteroForce", (1.0, 1.0, 1.0, 1.0)))
cases["elastic3D_OPT5"] = opt5(cases["elastic3D_OPT3"])
