# Vertical SH modes (k = 0) of slices of the flattened PREM column: one-way delay of the scheme near T = 40 s, in s. slices.jl h
include("layers.jl"); using Serialization, Statistics; BLAS.set_num_threads(1); W = W3(); ENV["CMB"] = "1"; ref = deserialize(joinpath(@__DIR__, "outputs", "sphereCMB_ext.jls")); R = ref.R; prof = ref.prof; r_of(z) = R * exp(z / R)
src = read(joinpath(@__DIR__, "box30.jl"), String); include_string(Main, src[findfirst("function matAt", src)[1]:findfirst("xmax = ", src)[1]-1])
zc = -R * log(ref.bottom[1] / R); h = zc / (55round(Int, zc / parse(Float64, ARGS[1]) / 55)); nz = round(Int, zc / h) + 1; z(k) = (k - nz) * h; node = [matAt(z(k)) for k in 1:nz]; dt = 0.3h / maximum(sqrt((m[2] + 2m[3]) / m[1]) for m in node)
sc = (1 / 3.3, dt^2 / h^2 / 3.3, dt^2 / h^2 / 3.3); disc = [R * log(t / R) for t in ref.top if t < R - 0.1]
function fe(z1, z2; dz=0.5); cuts = [z1; sort(filter(d -> z1 < d < z2, disc)); z2]; H = Float64[]; M = NTuple{2,Float64}[]; for i in 1:length(cuts)-1; n = ceil(Int, (cuts[i+1] - cuts[i]) / dz); e = range(cuts[i], cuts[i+1], n + 1); for j in 1:n; m = matAt((e[j] + e[j+1]) / 2); push!(H, step(e)); push!(M, (m[1], m[3])); end; end
    N = length(H); d, a, o = zeros(N + 1), zeros(N + 1), zeros(N); for i in 1:N; d[i] += M[i][2] / H[i]; d[i+1] += M[i][2] / H[i]; o[i] = -M[i][2] / H[i]; a[i] += M[i][1] * H[i] / 2; a[i+1] += M[i][1] * H[i] / 2; end; s = 1 ./ sqrt.(a)
    sqrt.(eigvals(SymTridiagonal(d .* s .^ 2, o .* s[1:N] .* s[2:end]), 2:min(N, 60))), sum(H .* sqrt.(first.(M) ./ last.(M))); end
for (nm, a, b) in (("whole", -zc, 0.0), ("D'' to 771", -zc, -900.0), ("below 2741 and 200 km above", -zc, -3300.0), ("2600 to 900", -3300.0, -900.0), ("900 to 300", -900.0, -300.0), ("300 to 60", -300.0, -60.0), ("60 to 0", -200.0, 0.0))
    k1, k2 = clamp(round(Int, a / h) + nz, 1, nz), round(Int, b / h) + nz; gap = Dict{Int,NTuple{3,Float64}}(); an = Dict{Int,NTuple{12,Float64}}(); sp = Set([1, k2 - k1 + 1])
    for k in k1:k2-1; any(d -> z(k) <= d <= z(k + 1), disc) || continue; g, d = backus([matAt(z(k) + h * (i - 0.5) / 400) for i in 1:400]); gap[k-k1+1] = g .* sc; an[k-k1+1] = scaleRest(d, sc); push!(sp, k - k1 + 1, k - k1 + 2); end
    n = k2 - k1 + 1; rows = layerRows(W, [m .* sc for m in node[k1:k2]], gap, sp; aniso=an); A, L1, L2 = (real.(bloch(rows[m], n, 0.0, 0.0)[2:3:end, 2:3:end]) for m in 1:3); Q = Diagonal([1 / sum(v for (r, dx, dy, c, v) in rows[1] if r == 3k - 1 && c % 3 == 2) for k in 1:n])
    v = abs.(angle.(growth(A, L1, L2, Matrix(Q), 2)[2])) ./ dt; w, tt = fe(z(k1), z(k2)); i = argmin(abs.(w .- 2π / 40)); x = v[argmin(abs.(v .- w[i]))]
    @printf("h %4.1f %-30s one-way time %6.1f s, mode at %.1f s: delay %+.4f s\n", h, nm, tt, 2π / w[i], -(x / w[i] - 1) * tt)
end
