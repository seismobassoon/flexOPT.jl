# Love waves of the scheme (k = 2 march, matrices of layers.jl) on the flattened PREM column of box30.jl against fine finite elements: phase-speed error. love.jl h
include("layers.jl"); using Serialization, Statistics; BLAS.set_num_threads(2); W = W3(); h = parse(Float64, ARGS[1]); src = read(joinpath(@__DIR__, "box30.jl"), String)
ref = deserialize(joinpath(@__DIR__, "outputs", "sphere30_h2.0.jls")); R = ref.R; prof = ref.prof; r_of(z) = R * exp(z / R)
include_string(Main, src[findfirst("function matAt", src)[1]:findfirst("xmax = ", src)[1]-1]); nz = ceil(Int, 900 / h) + 1; z(k) = (k - nz) * h
node = [matAt(z(k)) for k in 1:nz]; vmax = sqrt(maximum((m[2] + 2m[3]) / m[1] for m in node)) * 1.03; dt = 0.3h / vmax; sc = (1 / 3.3, dt^2 / h^2 / 3.3, dt^2 / h^2 / 3.3); disc = [R * log(t / R) for t in ref.top if t < R - 0.1]
gap = Dict{Int,NTuple{3,Float64}}(); an = Dict{Int,NTuple{12,Float64}}(); sp = Set([1, nz]); for k in 1:nz-1; any(d -> z(k) <= d <= z(k + 1), disc) || continue
    q = [matAt(z(k) + h * (i - 0.5) / 400) for i in 1:400]; g, d = backus(q); gap[k] = g .* sc; an[k] = scaleRest(d, sc); push!(sp, k, k + 1); end
rows = layerRows(W, [n .* sc for n in node], gap, sp; aniso=an)
function loveRef(kk; dz=1.0)                                        # rad/s
    N = round(Int, (nz - 1) * h / dz) + 1; e = range(-(nz - 1) * h, 0, N); d, o, m, mo = zeros(N), zeros(N - 1), zeros(N), zeros(N - 1)
    for i in 1:N-1; a = matAt((e[i] + e[i+1]) / 2); d[i] += a[3] / dz + a[3] * kk^2 * dz / 3; d[i+1] += a[3] / dz + a[3] * kk^2 * dz / 3; o[i] += -a[3] / dz + a[3] * kk^2 * dz / 6; m[i] += a[1] * dz / 3; m[i+1] += a[1] * dz / 3; mo[i] += a[1] * dz / 6; end
    sqrt.(eigvals(Symmetric(Matrix(SymTridiagonal(d, o))), Symmetric(Matrix(SymTridiagonal(m, mo)))))[1:3]
end
for T in (50, 40, 30, 25, 20); kk = 2π / T / 4.45; w = loveRef(kk); v = schemeModes(rows, nz, kk * h) ./ dt
    @printf("h %.0f, near %d s: %s\n", h, T, join((@sprintf("mode %d T %.1f s c %.3f km/s error %+.3f %%", i, 2π / w[i], w[i] / kk, 100(v[argmin(abs.(v .- w[i]))] / w[i] - 1)) for i in 1:3), " | ")); end
