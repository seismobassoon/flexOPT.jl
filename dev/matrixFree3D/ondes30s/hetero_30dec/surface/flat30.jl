# Control without the march: same flattened medium, 1-D linear finite elements in z and Bessel integral over k (= sum over k_n of a disc of radius Rd), against the sphere.
using Serialization, LinearAlgebra, Printf
j1(x) = ccall((:j1, "libm"), Float64, (Float64,), x)
ref = deserialize(joinpath(@__DIR__, "outputs", "sphere30_h2.0.jls")); R = ref.R; dz = 2.0
# elements of equal thickness inside each zone, spherical to flattened; down to the core-mantle boundary
Z = Float64[]; M3 = NTuple{2,Float64}[]
for a in eachindex(ref.top)
    q = ref.prof[41*(a-1)+1:41a]; zb, zt = R * log(ref.bottom[a] / R), R * log(ref.top[a] / R); n = ceil(Int, (zt - zb) / dz); e = range(zb, zt, n + 1); isempty(Z) && push!(Z, zb)
    for i in 1:n; r = R * exp((e[i] + e[i+1]) / 2R); x = (r - q[1].r) / (q[end].r - q[1].r) * 40; m = clamp(floor(Int, x), 0, 39); t = x - m; f(s) = (1 - t) * getfield(q[m+1], s) + t * getfield(q[m+2], s); push!(Z, e[i+1]); push!(M3, (f(:rho) * (r / R)^5, f(:mu) * (r / R)^3)); end
end
N = length(Z); H = diff(Z); is = argmin(abs.(Z .+ ref.zf)); fr = (-ref.zf - Z[is-(Z[is]>-ref.zf)]); i0 = is - (Z[is] > -ref.zf); fr /= H[i0]
Kd, Ke, Md, Me, Sd, Se = (zeros(N) for _ in 1:6); for i in 1:N-1; r, m = M3[i]; h = H[i]; Kd[i] += m / h; Kd[i+1] += m / h; Ke[i] -= m / h; Md[i] += r * h / 3; Md[i+1] += r * h / 3; Me[i] += r * h / 6; Sd[i] += m * h / 3; Sd[i+1] += m * h / 3; Se[i] += m * h / 6; end
dk = 1 / R; U = zeros(ComplexF64, length(ref.ws), 4); b = zeros(ComplexF64, N); b[i0] = 1 - fr; b[i0+1] = fr
Threads.@threads for i in eachindex(ref.ws); w = ref.ws[i] - im * ref.wI
    for l in 1:ceil(Int, ref.ws[i] * R / 2.5)+350; kk = (l + 0.5) * dk; k2 = (l - 1) * (l + 2) / R^2; g = (SymTridiagonal(Kd .+ k2 .* Sd .- w^2 .* Md, (Ke.+k2 .* Se.-w^2 .* Me)[1:N-1]) \ b)[N]
        for (j, d) in enumerate(ref.deg); x = d * π / 180; U[i, j] += g * kk^2 / 4π * j1(kk * x * R) * dk * sqrt(x / sin(x)); end; end
end
for T in (50, 40, 30, 25, 20); i = argmin(abs.(ref.ws .- 2π / T)); println("  $T s, flattened layers / sphere: ", join((@sprintf("%.4f (%+.2f s)", abs(U[i, j] / ref.U[i, j]), -angle(U[i, j] / ref.U[i, j]) * T / 2π) for j in 1:4), "  ")); end
@printf("  overall |flat - sphere|/|sphere|: %s\n", join((@sprintf("%.2f %%", 100norm(U[:, j] - ref.U[:, j]) / norm(ref.U[:, j])) for j in 1:4), " "))
