# ScS window: flattened 1-D finite elements (no march), steps 4, 2, 1 km, against the extrapolated sphere; and the vertical S time CMB-surface in the flattened model at the nodes.
using Serialization, LinearAlgebra, Printf; j1(x) = ccall((:j1, "libm"), Float64, (Float64,), x)
ref = deserialize(joinpath(@__DIR__, "outputs", "sphereCMB_ext.jls")); R = ref.R; prof = ref.prof; r_of(z) = R * exp(z / R); src = read(joinpath(@__DIR__, "box30.jl"), String)
include_string(Main, src[findfirst("function matAt", src)[1]:findfirst("xmax = ", src)[1]-1]); ts = 920:0.1:1150
rick(t) = (x = π / 40 * (t - 80); (1 - 2x^2) * exp(-x^2)); Sw = [sum(rick(t) * cis(-(w - im * ref.wI) * t) for t in 0:0.25:200) * 0.25 for w in ref.ws]
tap(w) = (f = 30w / 2π; f < 1 ? 1.0 : f > 1.25 ? 0.0 : 0.5 + 0.5cos(π * (f - 1) / 0.25)); tr(U, j) = [real(sum(tap(w) * U[i, j] * Sw[i] * cis(w * t) for (i, w) in enumerate(ref.ws))) * ref.ws[2] / π * exp(ref.wI * t) for t in ts]
lag(x, y) = (c = [sum(x[max(1, 1 + n):min(end, end + n)] .* y[max(1, 1 - n):min(end, end - n)]) for n in -20:20]; m = clamp(argmax(c), 2, 40); (m - 21 + 0.5 * (c[m-1] - c[m+1]) / (c[m-1] - 2c[m] + c[m+1])) * 0.1)
function flat(dz)
    Z = Float64[]; M = NTuple{2,Float64}[]; src = 0
    cuts = sort(unique([R .* log.(ref.bottom ./ R); 0.0; -ref.zf])); push!(Z, cuts[1])
    for a in 1:length(cuts)-1; n = ceil(Int, (cuts[a+1] - cuts[a]) / dz); e = range(cuts[a], cuts[a+1], n + 1); for i in 1:n; m = matAt((e[i] + e[i+1]) / 2); push!(Z, e[i+1]); push!(M, (m[1], m[3])); end; cuts[a+1] ≈ -ref.zf && (src = length(Z)); end
    N = length(Z); H = diff(Z); K, Ke, D, De, S, Se = (zeros(N) for _ in 1:6)
    for i in 1:N-1; r, m = M[i]; h = H[i]; K[i] += m / h; K[i+1] += m / h; Ke[i] -= m / h; D[i] += r * h / 3; D[i+1] += r * h / 3; De[i] += r * h / 6; S[i] += m * h / 3; S[i+1] += m * h / 3; Se[i] += m * h / 6; end
    U = zeros(ComplexF64, length(ref.ws), 4)
    Threads.@threads for i in eachindex(ref.ws); w = ref.ws[i] - im * ref.wI; b = zeros(ComplexF64, N); b[src] = 1
        tap(ref.ws[i]) == 0 && continue
        for l in 1:ceil(Int, ref.ws[i] * R / 2.5)+350; k = (l + 0.5) / R; k2 = (l - 1) * (l + 2) / R^2; g = (SymTridiagonal(K .+ k2 .* S .- w^2 .* D, (Ke.+k2 .* Se.-w^2 .* De)[1:N-1]) \ b)[N]; for (j, d) in enumerate(ref.deg); x = d * π / 180; U[i, j] += g * k^2 / 4π * j1(k * x * R) / R * sqrt(x / sin(x)); end; end; end
    U
end
Us = [flat(dz) for dz in (2.0, 1.0)]; ext = Us[2] .+ (Us[2] .- Us[1]) ./ 3
for j in 1:4; s = tr(ref.U, j); println(ref.deg[j], " deg: ScS flattened later than the sphere by (dz 2, 1 km, extrapolated) ", join((@sprintf("%+.3f s", lag(tr(u, j), s)) for u in (Us..., ext)), ", ")); end
