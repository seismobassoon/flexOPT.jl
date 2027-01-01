# dev/notebooksBoundaries/spongeReflection.jl -- what the Cerjan edges (velocity sponge of src/) send back
#   julia -t2 --project=. dev/notebooksBoundaries/spongeReflection.jl
# The exact Rayleigh packet of rayleigh2D.jl runs along a flat ghost free surface (OPT3) into the right edge; once a perfect
# mirror would have brought it back to its start, the velocity left in the physical box is compared with the initial one.
# The sponge multiplies the velocity by exp(-damping * dist^2) at EVERY step: its rate is damping * dist^2 / dt, so the same
# `damping` is stronger when dt is smaller. ENV: DAMPINGS="5.3e-3,...", WIDTHS="24,48", REFINEMENT (dt divided by it)
ENV["SCHEME"] = "OPT3"; ENV["CASES"] = ""
source = first(split(read(joinpath(@__DIR__, "rayleigh2D.jl"), String), "scheme == \"FD3\" ? runFD3()"))
include_string(Main, String(source), joinpath(@__DIR__, "rayleigh2D.jl"))
refinement = parse(Int, get(ENV, "REFINEMENT", "2")); τ = dt / refinement
numbers(name, default) = parse.(Float64, split(get(ENV, name, default), ","))
function reflected(damping, width)
    x = collect(-50:50) .* h; z = collect(-50:6) .* h; o = ones(length(x), length(z))
    models = [o, (vp^2 - 2vs^2) * (τ / h)^2 .* o, vs^2 * (τ / h)^2 .* o]
    cerjan = width == 0 ? nothing : flexOPT.CerjanBoundarySpec((width, width), (width, 0); damping)
    s = ghostFreeSurface(recipe, parameters, models, (p, q) -> q, (x, z); cerjan)
    NP = s.NpointsSpace; X, Z = s.axes
    field(t) = (u = zeros(NP, 2); for (l, (p, q)) in enumerate(Iterators.product(X, Z))
        -q > -5h && ((u[l, 1], u[l, 2]) = exact(p - c * t, -q)); end; u)
    box = [l for (l, (p, q)) in enumerate(Iterators.product(X, Z)) if abs(p) <= 50h && -50h <= q <= 0]
    known = cat(field(-τ), field(0.0); dims=3); speed() = norm(known[box, :, 2] - known[box, :, 1]); start = speed()
    p = flexOPT.equationAlignment(s, 2NP); F = lu(s.A_unknown[p, :]); b = copy(s.b_template)
    force = zeros(s.NforcePoints * s.NForceField * 3)
    for _ in 1:ceil(Int, 100h / c / τ)
        s.b_fun!(b, vcat(vec(known), force)); u = F \ b[p]
        s.sponge === nothing || flexOPT.applyVelocitySponge!(u, vec(known[:, :, 2]), s.sponge, NP, 2)
        known[:, :, 1] .= known[:, :, 2]; known[:, :, 2] .= reshape(u, NP, 2)
    end
    100speed() / start
end
for width in Int.(numbers("WIDTHS", "24")), damping in numbers("DAMPINGS", "5.3e-3,5e-4,1e-4,5e-5,2e-5,1e-5")
    @printf("SPONGE width %2d, damping %.1e, rate at the outer edge x dt = %.3f: %.1f %% of the velocity is sent back\n",
        width, damping, damping * width^2, reflected(damping, width))
end
