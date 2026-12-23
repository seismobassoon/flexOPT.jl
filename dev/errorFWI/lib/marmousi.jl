# Marmousi-2 (Martin et al. 2006) as a continuous model: Vs and ρ from the tomography file of specfem2d
# (10 m grid made from the original SEGY files, water replaced by the first solid layer, light Gaussian
# smoothing made for 5 Hz), smoothed again by a Gaussian of standard deviation σ. The continuous model is
# the cubic B-spline series whose coefficients are the smoothed samples: the same C² function on every grid.
const MARM_FILE = get(ENV, "EF_MARMOUSI2", "/Users/nobuaki/Documents/Github/othersPackages/specfem2d/EXAMPLES/real_world/Marmousi2/DATA/tomography_model_marmousi2.xyz.bin")
struct Marm; vs::Matrix{Float64}; ρ::Matrix{Float64}; d::Float64; end          # [ix, iz], iz = 1 at depth 0
function marmRaw()
    isfile(MARM_FILE) || error("Marmousi-2 not found: $MARM_FILE")
    open(MARM_FILE) do io
        read(io, Int32) == 56 || error("unexpected header"); h = [read(io, Float32) for _ in 1:14]; read(io, Int32)
        nx, nz = round(Int, h[7]), round(Int, h[8]); read(io, Int32) == 4 * 5 * nx * nz || error("unexpected size")
        d = zeros(Float32, 5, nx * nz); read!(io, d); f(k) = Float64.(reverse(reshape(d[k, :], nx, nz); dims=2))      # z is positive up
        Marm(f(4), f(5), h[5])
    end
end
function gaussSmooth(M, s)                                                       # s in samples; mirror at the edges
    s == 0 && return M
    n = ceil(Int, 5s); w = exp.(-(-n:n) .^ 2 ./ 2s^2); w ./= sum(w)
    g(A) = (N = size(A, 1); mir(i) = i < 1 ? 2 - i : i > N ? 2N - i : i; reduce(vcat, [sum(w[k+n+1] .* A[mir(i + k):mir(i + k), :] for k in -n:n) for i in 1:N]))
    return permutedims(g(permutedims(g(M))))
end
marmousi(σ) = (m = marmRaw(); Marm(gaussSmooth(m.vs, σ / m.d), gaussSmooth(m.ρ, σ / m.d), m.d))
function spl(A, d, x, z)
    u, v = x / d + 1, z / d + 1; i0, j0 = floor(Int, u), floor(Int, v)
    sum(A[i, j] * bs3(u - i) * bs3(v - j) for i in i0-1:i0+2, j in j0-1:j0+2)
end
