# dev/geodynamica_dec2026/stages/flute_render.jl -- "photo" of the parametric Boehm flute of flute.jl /
# flute_notes.jl (CairoMakie, lit 3-D surfaces), with an inset of the 2-D air/metal section actually computed
# (OPT3 grid, dx = FLUTE.dx). Geometry from the SAME parameters: bore 19 mm, silver wall 0.4 mm, cork-to-foot
# 0.62 m, embouchure 11 mm at 17 mm from the cork, tone holes of Boehm's schema (13.2 mm, x_n = 670 · 2^(−n/12)
# − 51.5 mm). Decorative parts that the computation does NOT contain are drawn lighter (lip plate, key cups,
# rod, crown, tenon rings) and say so in the caption: keys are drawn open above every hole.
# Run:  julia --project=. dev/geodynamica_dec2026/run.jl fluterender
using CairoMakie, LinearAlgebra, Printf   # GLMakie segfaults without a monitor here (GLFW): CairoMakie 3-D
CairoMakie.activate!()

FR = (L=0.62, a=9.5e-3, wall=0.4e-3, emb=(x=0.017, w=0.011, l=0.010), d=13.2e-3, datum=51.5e-3, lowC=618.5e-3,
    n=1:12, dx=0.2e-3, head=0.20, crownL=0.035)
frXh(n) = (FR.lowC + FR.datum) * 2.0^(-n / 12) - FR.datum

# metallic look: colour by the direction of the surface normal relative to a fixed "studio" reflection
# (a cheap environment map: bright band above, dark band below), no Lambert shading.
frMetal = cgrad([RGBf(0.18, 0.19, 0.21), RGBf(0.55, 0.56, 0.60), RGBf(0.97, 0.97, 0.98), RGBf(0.70, 0.71, 0.74),
    RGBf(0.35, 0.36, 0.39), RGBf(0.80, 0.81, 0.84)], [0, 0.25, 0.42, 0.55, 0.75, 1.0])
frRefl(ny, nz) = clamp(0.5 + 0.45 * (0.85nz - 0.5ny), 0, 1)
"Cylinder (axis x) surface from x0 to x1, radius r, centred at (y, z) = (0, 0)."
function frTube!(ax, x0, x1, r; tint=1.0)
    θ = range(0, 2π, length=180); xs = range(x0, x1, length=max(2, ceil(Int, (x1 - x0) / 1e-3)))   # fine in x: Axis3 clips whole faces
    X = [x for x in xs, t in θ]; Y = [r * cos(t) for x in xs, t in θ]; Z = [r * sin(t) for x in xs, t in θ]
    C = [tint * frRefl(cos(t), sin(t)) for x in xs, t in θ]
    surface!(ax, X, Y, Z; color=C, colormap=frMetal, colorrange=(0, 1), shading=NoShading)
end
"Disc of radius r at centre c with normal n (key cup / lip plate), with a rim."
function frDisc!(ax, c, n, r; h=0.6e-3, tint=0.95)
    n = normalize(n); u = normalize(cross(n, abs(n[1]) < 0.9 ? [1.0, 0, 0] : [0, 1.0, 0])); v = cross(n, u)
    θ = range(0, 2π, length=96); ρs = range(0, r, length=10)
    P(ρ, t, s) = c .+ ρ .* (cos(t) .* u .+ sin(t) .* v) .+ s .* n
    top = [P(ρ, t, h) for ρ in ρs, t in θ]
    surface!(ax, getindex.(top, 1), getindex.(top, 2), getindex.(top, 3);
        color=[tint * clamp(0.55 + 0.4 * (ρ / r) * cos(t - 0.8), 0, 1) for ρ in ρs, t in θ], colormap=frMetal, colorrange=(0, 1), shading=NoShading)
    rim = [P(r, t, s) for s in (0.0, h), t in θ]
    rc = [(d = cos(t) .* u .+ sin(t) .* v; tint * frRefl(d[2], d[3])) for s in (0.0, h), t in θ]
    surface!(ax, getindex.(rim, 1), getindex.(rim, 2), getindex.(rim, 3); color=rc, colormap=frMetal, colorrange=(0, 1), shading=NoShading)
end
"Dark opening of a hole on the tube top (length lx along the axis, width w)."
function frHole!(ax, x, lx, w; R=FR.a + FR.wall)
    θ = range(0, 2π, length=64); ρs = range(0, 1, length=6)
    X = [x + ρ * lx / 2 * cos(t) for ρ in ρs, t in θ]; Y = [ρ * w / 2 * sin(t) for ρ in ρs, t in θ]
    Z = [sqrt(max(R^2 - y^2, 0)) + 0.05e-3 for y in Y]
    surface!(ax, X, Y, Z; color=fill(0.0, size(X)), colormap=[RGBf(0.02, 0.02, 0.03), RGBf(0.02, 0.02, 0.03)], colorrange=(0, 1), shading=NoShading)
end
function frFlute!(ax; keys=true)
    R = FR.a + FR.wall
    frTube!(ax, 0.0, FR.L, R)                                                # the computed tube
    frTube!(ax, -FR.crownL, 0.0, R * 1.08; tint=0.9)                        # crown (not computed)
    for xr in (FR.head - 0.004, FR.head, 0.53)                               # rings (not computed)
        frTube!(ax, xr - 0.003, xr + 0.003, R * 1.06; tint=1.05)
    end
    frDisc!(ax, [FR.emb.x, 0, R + 0.4e-3], [0, 0.1, 1], 0.016; h=0.9e-3)    # lip plate (not computed)
    frHole!(ax, FR.emb.x, FR.emb.w, FR.emb.l; R=R + 1.4e-3)                 # embouchure (computed)
    for n in FR.n
        x = frXh(n); frHole!(ax, x, FR.d, FR.d)
        keys && frDisc!(ax, [x, -0.006, R + 0.0065], [0, -0.45, 1], 0.0085; h=1.4e-3)   # open key (not computed)
    end
end
frAx(pos; kw...) = (ax = Axis3(pos; aspect=:data, kw...); hidedecorations!(ax); hidespines!(ax); ax.xypanelvisible = false;
    ax.xzpanelvisible = false; ax.yzpanelvisible = false; ax)

let fig = CairoMakie.Figure(size=(2400, 1500), backgroundcolor=:white)
    ax1 = frAx(fig[1, 1:3]; azimuth=-1.65, elevation=0.30, perspectiveness=0.25, protrusions=0)
    frFlute!(ax1); limits!(ax1, -0.04, 0.63, -0.03, 0.03, -0.03, 0.03)
    ax2 = frAx(fig[2, 1]; azimuth=-0.9, elevation=0.45, perspectiveness=0.45, protrusions=0, title="head joint (close-up)")
    frFlute!(ax2); limits!(ax2, -0.035, 0.065, -0.03, 0.03, -0.02, 0.03)
    ax3 = frAx(fig[2, 2]; azimuth=-1.1, elevation=0.5, perspectiveness=0.45, protrusions=0, title="tone holes and (open) keys")
    frFlute!(ax3); limits!(ax3, 0.40, 0.52, -0.03, 0.03, -0.02, 0.03)
    ax4 = frAx(fig[2, 3]; azimuth=-1.1, elevation=0.5, perspectiveness=0.45, protrusions=0, title="the computed body only (no decorative parts)")
    frTube!(ax4, 0.0, FR.L, FR.a + FR.wall); frHole!(ax4, FR.emb.x, FR.emb.w, FR.emb.l); for n in FR.n; frHole!(ax4, frXh(n), FR.d, FR.d); end
    limits!(ax4, 0.40, 0.52, -0.03, 0.03, -0.02, 0.03)
    Label(fig[0, 1:3], "Parametric Boehm flute of the computation (silver tube 0.62 m, bore 19 mm, wall 0.4 mm, embouchure 11 mm, 12 tone holes of Boehm's schema); lip plate, keys, crown and rings are decorative", fontsize=20)
    # inset: the 2-D half section near the embouchure, nodes coloured by medium (air / silver / open hole)
    a = FR.a; dx = FR.dx; xs = 0:dx:0.040; Nz = 1 + round(Int, a / dx) + round(Int, FR.wall / dx)
    zs = ((1:Nz) .- 1) .* dx
    M = [z <= a + 1e-12 || abs(x - FR.emb.x) <= FR.emb.w / 2 ? 1.0 : 2.0 for x in xs, z in zs]
    axS = CairoMakie.Axis(fig[3, 1:2], aspect=DataAspect(), xlabel="x from the cork (mm)", ylabel="z (mm)",
        title=@sprintf("Computed 2-D half section (OPT3 grid, dx = %.1f mm): air (pressure p) blue, silver (displacement u) grey", 1e3dx))
    heatmap!(axS, 1e3 .* xs, 1e3 .* zs, M, colormap=[RGBf(0.62, 0.78, 0.95), RGBf(0.62, 0.63, 0.66)], colorrange=(1, 2))
    scatter!(axS, vec([1e3x for x in xs[1:5:end], z in zs[1:5:end]]), vec([1e3z for x in xs[1:5:end], z in zs[1:5:end]]), markersize=1.5, color=(:black, 0.4))
    lines!(axS, [0, 40], [1e3a, 1e3a], color=:black, linewidth=1)
    text!(axS, 1e3FR.emb.x, 1e3(a + FR.wall) + 0.4, text="embouchure: p = 0", align=(:center, :bottom), fontsize=14)
    text!(axS, 30, 1e3a / 2, text="air:  −ω²p/(ρc²) − ∇·(∇p/ρ) = s", fontsize=14)
    text!(axS, 30, 1e3a + 0.6, text="wall face: σ·n = −p n,  ∂p/∂n = ρω² u·n", fontsize=12)
    text!(axS, 1, 0.3, text="axis: ∂p/∂z = 0", fontsize=12); text!(axS, 0.3, 4, text="cork: ∂p/∂x = 0", rotation=π/2, fontsize=12)
    ylims!(axS, -0.5, 1e3(a + FR.wall) + 2.5)
    axZ = CairoMakie.Axis(fig[3, 3], aspect=DataAspect(), xlabel="x (mm)", ylabel="z (mm)", title="wall, grid nodes (zoom)")
    xz = 0.0105:dx:0.0135; zz = (a - 1.0e-3):dx:(a + FR.wall + 0.6e-3)
    for x in xz, z in zz
        c = z > a + FR.wall + 1e-12 ? :white : (z <= a + 1e-12 || abs(x - FR.emb.x) <= FR.emb.w / 2) ? RGBf(0.2, 0.45, 0.85) : RGBf(0.35, 0.35, 0.38)
        c == :white || scatter!(axZ, [1e3x], [1e3z], color=c, markersize=12)
    end
    lines!(axZ, 1e3 .* [first(xz), last(xz)], 1e3 .* [a, a], color=:black); lines!(axZ, 1e3 .* [FR.emb.x - FR.emb.w / 2, FR.emb.x - FR.emb.w / 2], 1e3 .* [a, a + FR.wall], color=:red)
    rowsize!(fig.layout, 1, Relative(0.30)); rowsize!(fig.layout, 2, Relative(0.33))
    geoSave(fig, "flute_model")
end
