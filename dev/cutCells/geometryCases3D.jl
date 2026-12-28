# dev/cutCells/geometryCases3D.jl -- the 3-D topography cases, defined ONCE for every code
#
# Plain Julia (LinearAlgebra only). Coordinates (x, y, z), z positive upward, metres.
# Same medium, source time function and grid spacing as the 2-D cases (geometryCases.jl);
# the box is smaller (3-D cost).
#
# Cases
#   flat3D          free surface z = 0                                  (θ = 0)
#   oblique10       plane with unit normal n = (-sinθ cosφ, -sinθ sinφ, cosθ), θ = 10°, φ = 30°
#   oblique20       same, θ = 20°, φ = 30°
# An oblique case is the flat case RIGIDLY ROTATED by R (rotation about ez × n by θ):
# surface, source, force (= n) and receivers rotate together, the grid does not.
# So its components (u_1, u_2, u_n) = Rᵀ u equal the flat (u_x, u_y, u_z) at the same
# receiver: the exact reference is the flat solution.
#
# Flat-frame geometry: source (0, 0, -6 km), force along +z (outward normal);
# receivers on two lines, 9 each: x' = -5, -2.5, 0, 2.5, 5 km at y' = 0, then
# y' = -5, -2.5, 2.5, 5 km at x' = 0; deep line z' = -3 km, shallow line z' = -1 km.
# Box: ±8 km around the source, 8 km below it, 10 Cerjan cells (sides, bottom), 6 s --
# sized for memory (OPT3 3-D operators ~15 kB per node, plus copies while installing rows).
# Receiver x'=y'=0 is directly above the source: u_1 = u_2 = 0 there by symmetry.

using LinearAlgebra

# ENV FLEXOPT_3D_DX (m, default 500): grid spacing of flexOPT (cost study, Dec 2026); the source
# Gaussian (σ = 500 m) is then sampled on these nodes. Leave it unset for the SPECFEM3D runs.
# ENV CMAME_3D_SET = standard (default: the runs of the submitted tables up to 20 Dec 2026) | hf.
# hf (N. Fuji, 20 Dec 2026 evening: "more signal, higher frequency, a box without absorbing-boundary trouble"):
# Ricker 1 Hz (delay 1.2 s), Gaussian σ = 375 m truncated at 3.5σ (sampled at h <= 1.33σ: by Poisson summation the
# node sums of the low moments are exact to ~1e-5), source at 3 km depth, receivers at 2 km and 1 km depth (cubic interpolation needs two nodes below the surface at 500 m) with offsets up to
# 4 km, box ±12 km and 9 km below the source, 4 s: P, S, the surface reflections and the Rayleigh wave arrive
# before the first possible return from the absorbing layers.
# ph (N. Fuji, 20 Dec 2026 night: "seismologists like to see phases, show P, S, ..."): source function of hf, force
# inclined at 45° in the (x, z) plane (P and S both radiated towards the receivers), nine receivers at offsets
# 3–9 km (every 750 m) along x, at 1 km (above the interface of layer3D) and 4 km depth (below it), box
# -12 … 19.5 km × ±13.5 km, 13.5 km below the source, 5 s: S - P reaches 1.1 s at 9 km.
const CMAME_3D_SET = get(ENV, "CMAME_3D_SET", "standard")
CMAME_3D_SET in ("standard", "hf", "ph") || error("CMAME_3D_SET = $CMAME_3D_SET (standard | hf | ph)")
const HF3D = CMAME_3D_SET in ("hf", "ph")
const GC3 = CMAME_3D_SET == "ph" ?
    (vp=6000.0, vs=3464.0, rho=2700.0, dx=parse(Float64, get(ENV, "FLEXOPT_3D_DX", "500")),
    duration=5.0, force=1e10, sigma=375.0, cutoff=3.5,
    sourceDepth=3e3, deepDepth=4e3, shallowDepth=1e3,
    lineOffsets=collect(3e3:750.0:9e3), crossOffsets=Float64[],
    halfWidth=13.5e3, below=13.5e3, voidCapCells=3, cerjanCells=10, azimuth=30.0) : CMAME_3D_SET == "hf" ?
    (vp=6000.0, vs=3464.0, rho=2700.0, dx=parse(Float64, get(ENV, "FLEXOPT_3D_DX", "500")),
    duration=4.0, force=1e10, sigma=375.0, cutoff=3.5,
    sourceDepth=3e3, deepDepth=2e3, shallowDepth=1e3,
    lineOffsets=[-4e3, -2e3, 0.0, 2e3, 4e3], crossOffsets=[-4e3, -2e3, 2e3, 4e3],
    halfWidth=12e3, below=9e3, voidCapCells=3, cerjanCells=10, azimuth=30.0) :
    (vp=6000.0, vs=3464.0, rho=2700.0, dx=parse(Float64, get(ENV, "FLEXOPT_3D_DX", "500")),
    duration=6.0, force=1e10, sigma=500.0, cutoff=2.0,
    sourceDepth=6e3, deepDepth=3e3, shallowDepth=1e3,
    lineOffsets=[-5e3, -2.5e3, 0.0, 2.5e3, 5e3], crossOffsets=[-5e3, -2.5e3, 2.5e3, 5e3],
    halfWidth=8e3, below=8e3, voidCapCells=3, cerjanCells=10, azimuth=30.0)

gc3Frequency() = HF3D ? 1.0 : 1.5 * GC3.vs / (16 * 500.0)   # 0.649500 Hz, as in 2-D
gc3Delay() = (HF3D ? 1.2 : 1.5) / gc3Frequency()             # 2.309469 s (standard)
function gc3Ricker(t)
    a = π * gc3Frequency() * (t - gc3Delay())
    (1 - 2a^2) * exp(-a^2)
end

const CASES3D = ("flat3D", "oblique10", "oblique20")
# hill3D (20 Dec 2026): Gaussian hill of hill3DField.jl (height 2.5 km, width 3 km, centre (3, 2) km) on z = 0;
# source, force and receivers as flat3D (no rotation)
const GH3 = (height=2500.0, width=3000.0, centre=(3000.0, 2000.0))
case3DTheta(case) = case in ("flat3D", "layer3D", "hill3D") ? 0.0 : case == "oblique10" ? 10.0 :
    case == "oblique20" ? 20.0 : error("unknown 3-D case $case")

# layer3D (17 Dec 2026, owner: 3-D benchmark with heterogeneity and the free surface): flat3D with a
# low-velocity layer of thickness GL3.depth over the half-space of GC3 (source in the half-space,
# receivers in the layer). The interface is a mesh boundary for SPECFEM3D; flexOPT samples the
# material at the nodes (a node exactly on the interface takes the half-space).
# hf set: a 2.5 km layer, so that the source (3 km depth) stays in the half-space and the receivers (1, 2 km) in the layer
const GL3 = (depth=HF3D ? 2.5e3 : 4e3, vp=4800.0, vs=2771.0, rho=2500.0)
"Material (vp, vs, ρ) at height z (m, z ≤ 0 in the solid) for a 3-D case."
case3DMaterial(case, z) = (case == "layer3D" && z > -GL3.depth) ? (GL3.vp, GL3.vs, GL3.rho) :
    (GC3.vp, GC3.vs, GC3.rho)
"""Moduli (ρ, λ, μ) of the node at height z, averaged over the cell [z - dx/2, z + dx/2] (volume
fraction of the layer, arithmetic mean of ρ, λ and μ); equal to the point values when the cell
does not contain the interface. ENV FLEXOPT_MATERIAL_POINT=1: point values (node on the interface
-> half-space)."""
function case3DModuli(case, z, dx)
    mod(m) = (m[3], m[3] * (m[1]^2 - 2m[2]^2), m[3] * m[2]^2)
    (case != "layer3D" || get(ENV, "FLEXOPT_MATERIAL_POINT", "0") == "1") && return mod(case3DMaterial(case, z))
    f = clamp((z + dx / 2 + GL3.depth) / dx, 0.0, 1.0)          # fraction of the cell above -GL3.depth
    mL, mH = mod((GL3.vp, GL3.vs, GL3.rho)), mod((GC3.vp, GC3.vs, GC3.rho))
    # ENV FLEXOPT_MATERIAL_AVG = arithmetic (default) | harmonic: ρ arithmetic, μ and M = λ + 2μ
    # harmonic (Backus average of a horizontal interface: stresses continuous across it)
    get(ENV, "FLEXOPT_MATERIAL_AVG", "arithmetic") == "harmonic" || return f .* mL .+ (1 - f) .* mH
    hm(a, b) = 1 / (f / a + (1 - f) / b)
    μ = hm(mL[3], mH[3]); M = hm(mL[2] + 2mL[3], mH[2] + 2mH[3])
    (f * mL[1] + (1 - f) * mH[1], M - 2μ, μ)
end
case3DAzimuth(case) = GC3.azimuth

"Unit outward normal of the free surface."
function case3DNormal(case)
    θ, φ = deg2rad(case3DTheta(case)), deg2rad(case3DAzimuth(case))
    [-sin(θ) * cos(φ), -sin(θ) * sin(φ), cos(θ)]
end

"Rotation flat frame -> grid frame (R ez = n); identity for flat3D."
function case3DRotation(case)
    n = case3DNormal(case)
    ez = [0.0, 0.0, 1.0]
    a = cross(ez, n)
    s = norm(a)
    s < 1e-14 && return Matrix{Float64}(I, 3, 3)
    a ./= s
    c = dot(ez, n)
    K = [0 -a[3] a[2]; a[3] 0 -a[1]; -a[2] a[1] 0]
    Matrix{Float64}(I, 3, 3) + s * K + (1 - c) * K * K
end

case3DToGrid(case, p) = case3DRotation(case) * collect(Float64, p)
"Grid components -> (u_1, u_2, u_n) (flat-frame components)."
case3DRotate(case, ux, uy, uz) = begin
    Rt = permutedims(case3DRotation(case))
    (Rt[1, 1] .* ux .+ Rt[1, 2] .* uy .+ Rt[1, 3] .* uz,
     Rt[2, 1] .* ux .+ Rt[2, 2] .* uy .+ Rt[2, 3] .* uz,
     Rt[3, 1] .* ux .+ Rt[3, 2] .* uy .+ Rt[3, 3] .* uz)
end

"Level set φ(x, y, z) = n · r: material where φ ≤ 0."
# ENV FLEXOPT_SURFACE_OFFSET = δ (fraction of Δx, default 0; 22 Dec 2026, grazed-node study): plane cases moved by δ Δx along n
const SURFACE_OFFSET3D = parse(Float64, get(ENV, "FLEXOPT_SURFACE_OFFSET", "0"))
case3DPhi(case) = case == "hill3D" ? ((x, y, z) -> z - case3DSurface(case)(x, y)) :
    (x, y, z) -> dot(case3DNormal(case), (x, y, z)) - SURFACE_OFFSET3D * GC3.dx
"Surface height z_s(x, y)."
function case3DSurface(case)
    # hf set (box ±12 km): the Gaussian tail lies millimetres above the node plane z = 0 far from the hill, which makes
    # the ghost least-squares fits there degenerate (LAPACK gesdd failures); the tail below ε = 1 m is cut,
    # h̃ = max(0, h − ε) H / (H − ε), for flexOPT and SPECFEM3D alike
    # ENV FLEXOPT_HILL_TAIL=1 (22 Dec 2026, grazed-node study): keep the whole Gaussian tail
    case == "hill3D" && HF3D && get(ENV, "FLEXOPT_HILL_TAIL", "0") != "1" && return (x, y) -> begin
        h = GH3.height * exp(-((x - GH3.centre[1])^2 + (y - GH3.centre[2])^2) / (2GH3.width^2))
        max(0.0, h - 1.0) * GH3.height / (GH3.height - 1.0)
    end
    case == "hill3D" && return (x, y) -> GH3.height * exp(-((x - GH3.centre[1])^2 + (y - GH3.centre[2])^2) / (2GH3.width^2))
    n = case3DNormal(case)
    (x, y) -> -(n[1] * x + n[2] * y) / n[3]
end
case3DSource(case) = case3DToGrid(case, (0.0, 0.0, -GC3.sourceDepth))
case3DForce(case) = CMAME_3D_SET == "ph" ? [1.0, 0.0, 1.0] ./ sqrt(2) : case3DNormal(case)

"Receivers: Dict(:deep|:shallow => [(x', y', grid point)]) in the order of the header."
function case3DReceivers(case)
    flat = vcat([(o, 0.0) for o in GC3.lineOffsets], [(0.0, o) for o in GC3.crossOffsets])
    Dict(line => [(xp=p[1], yp=p[2], r=case3DToGrid(case, (p[1], p[2], -depth))) for p in flat]
         for (line, depth) in ((:deep, GC3.deepDepth), (:shallow, GC3.shallowDepth)))
end

"""
    case3DGrid(case; dx=GC3.dx, padding=GC3.cerjanCells, halfWidth=GC3.halfWidth, below=GC3.below)

Model box (x, y, z axes, node multiples of dx) centred laterally on the source,
GC3.halfWidth to each side and GC3.below under the source, up to the highest surface
point over the PADDED lateral extent plus GC3.voidCapCells. Returns
(x, y, z) of the model box and (xw, yw, zw) of the whole grid including the
Cerjan padding (sides and bottom, none on top).
"""
function case3DGrid(case; dx=GC3.dx, padding=GC3.cerjanCells, halfWidth=GC3.halfWidth, below=GC3.below)
    s = case3DSource(case)
    snap(v) = round(v / dx) * dx
    cx, cy, cz = snap(s[1]), snap(s[2]), snap(s[3])
    W = halfWidth
    # ph: the receivers lie on one side of the source, so does the longer half of the box
    x = CMAME_3D_SET == "ph" && W == GC3.halfWidth ? collect((cx - 12e3):dx:(cx + 19.5e3)) : collect((cx - W):dx:(cx + W))
    y = collect((cy - W):dx:(cy + W))
    P = padding * dx
    zs = case3DSurface(case)
    top = case == "hill3D" ? GH3.height : maximum(zs(xx, yy) for xx in (x[1] - P, x[end] + P), yy in (y[1] - P, y[end] + P))
    z = collect((cz - below):dx:(ceil(top / dx) * dx + GC3.voidCapCells * dx))
    xw = collect((x[1] - P):dx:(x[end] + P))
    yw = collect((y[1] - P):dx:(y[end] + P))
    zw = collect((z[1] - P):dx:z[end])
    (x=x, y=y, z=z, xw=xw, yw=yw, zw=zw)
end

"Gaussian source weights on the nodes of (x, y, z): [(i, j, k, w)], Σw = 1."
function case3DSourceWeights(case, x, y, z)
    s = case3DSource(case)
    σ, rc = GC3.sigma, GC3.cutoff * GC3.sigma
    out = Tuple{Int,Int,Int,Float64}[]
    for k in eachindex(z), j in eachindex(y), i in eachindex(x)
        d2 = (x[i] - s[1])^2 + (y[j] - s[2])^2 + (z[k] - s[3])^2
        d2 <= rc^2 && push!(out, (i, j, k, exp(-d2 / (2σ^2))))
    end
    total = sum(last, out)
    [(i, j, k, w / total) for (i, j, k, w) in out]
end
