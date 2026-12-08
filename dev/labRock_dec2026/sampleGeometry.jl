# dev/labRock_dec2026/sampleGeometry.jl -- the Aji granite sample of Lai et al. (2021),
# defined ONCE for every stage (plain Julia, no flexOPT).
#
# Lai, Fuji, Katayama, Bonilla & Capdeville (2021), JGR Solid Earth 126, e2021JB021873,
# data of Zaima & Katayama (2018). SI units (m, s, kg).
#
# Frame: cylinder axis = z, sample centred on the origin, z in [-H/2, H/2].
# The two polished flats are the planes x = ±(R - flatCut): the transducers sit on them,
# source on x < 0, receiver on x > 0 (antipodal), so the source-receiver line is the x axis.
#
# Level sets (src/cutCells convention: φ <= 0 on the "−" side):
#   rockPhi  : − = rock,            + = jacket or void
#   outerPhi : − = rock + jacket,   + = void (free surface of the whole assembly)
# max(φ1, φ2, ...) of signed functions is used for the intersection of half-spaces /
# cylinders: its zero set is exact, it is not a distance (fine for cut cells, which
# only use the sign and the linear interpolation of φ inside each Kuhn simplex).
#
# Values marked PLACEHOLDER are not given in the text of the paper (only in Fig. 1)
# and must be confirmed before any run that is compared with data.

using LinearAlgebra

const LAB = (
    radius = 10.0e-3,          # 20 mm diameter
    height = 40.0e-3,          # 40 mm
    flatCut = 0.6e-3,          # 0.6 mm cut off each side -> flats 18.8 mm apart (Fig. 1b)
    jacket = 0.5e-3,           # PLACEHOLDER silicone thickness (Fig. 1c, yellow)
    jacketOnEnds = false,      # PLACEHOLDER jacket only on the lateral surface (Appendix A)
    # starting rock model (σ = 0): PLACEHOLDER inside the paper's ranges
    #   Vp 3700-5800, Vs 2660-3550 m/s, ρ = 2650 kg/m³ fixed, Qp 10-200, Qs 10-90
    rock = (vp = 5000.0, vs = 3000.0, rho = 2650.0, Qp = 100.0, Qs = 50.0),
    # Shin-Etsu KE45 W RTV silicone, Table 2 of the paper (Poisson 0.47-0.49)
    silicone = (vp = 1390.0, vs = 138.0, rho = 1050.0, Qp = 6.0, Qs = 4.0),
    zP = 0.0,                  # PLACEHOLDER height of the P transducer pair (Fig. 1a)
    zS = 0.0,                  # PLACEHOLDER height of the S transducer pair (Fig. 1a)
    transducerOffset = 0.25e-3,# setting (b), Fig. 2: source and receiver just OUTSIDE the rock flat
    # band of the data after the paper's filters: P 1.5-3.5 MHz, S 1.0-3.0 MHz; window ~8 μs
    tmax = 8.0e-6,
    fmaxP = 3.5e6, fmaxS = 3.0e6, fDominant = 2.0e6,
)

flatX() = LAB.radius - LAB.flatCut
outerRadius() = LAB.radius + LAB.jacket
outerFlatX() = flatX() + LAB.jacket
outerHalfHeight() = LAB.height / 2 + (LAB.jacketOnEnds ? LAB.jacket : 0.0)

rockPhi(r) = max(hypot(r[1], r[2]) - LAB.radius, abs(r[1]) - flatX(), abs(r[3]) - LAB.height / 2)
outerPhi(r) = max(hypot(r[1], r[2]) - outerRadius(), abs(r[1]) - outerFlatX(), abs(r[3]) - outerHalfHeight())

"Area of a disc of radius ρ cut by the two planes |x| = d (d < ρ)."
function cutDiscArea(ρ, d)
    segment = ρ^2 * acos(d / ρ) - d * sqrt(ρ^2 - d^2)
    π * ρ^2 - 2segment
end
rockVolume() = cutDiscArea(LAB.radius, flatX()) * LAB.height
outerVolume() = cutDiscArea(outerRadius(), outerFlatX()) * 2outerHalfHeight()

"Source (x < 0) and receiver (x > 0) positions for the pair `:P` or `:S` (setting b)."
function transducerPositions(pair::Symbol)
    z = pair === :P ? LAB.zP : pair === :S ? LAB.zS : error("pair must be :P or :S")
    x = flatX() + LAB.transducerOffset
    ([-x, 0.0, z], [x, 0.0, z])
end

"""
Grid axes for spacing `dx`: x, y symmetric around 0 with `margin` void cells beyond the
outer surface; z nodes on ±H/2 (end faces grid-aligned, only the lateral surface is cut).
"""
function sampleAxes(dx; margin = 3)
    nxy = ceil(Int, (outerRadius() + margin * dx) / dx)
    nzh = round(Int, LAB.height / 2 / dx)
    isapprox(nzh * dx, LAB.height / 2; rtol = 1e-9) || error("choose dx so that H/2 is a multiple of dx")
    nzo = ceil(Int, (outerHalfHeight() - LAB.height / 2) / dx) + margin
    x = collect((-nxy:nxy) .* dx)
    z = collect((-(nzh + nzo):(nzh + nzo)) .* dx)
    (x, copy(x), z)
end
