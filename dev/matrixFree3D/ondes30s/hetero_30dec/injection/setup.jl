# Model of box30.jl (flattened PREM without ocean, surface to CMB, both free for SH), one column, for any box size; optional smooth Vs anomaly.   needs h_km in H_KM
ENV["CMB"] = "1"; include("inject.jl"); let s = read(joinpath(LM, "box30.jl"), String), a = copy(ARGS); empty!(ARGS); push!(ARGS, get(ENV, "H_KM", "14")); include_string(Main, replace(s[1:findfirst("atten = QON", s)[1]-1], "@__DIR__" => "LM", "include(\"" => "include(LM * \"/"), "box30"); empty!(ARGS); append!(ARGS, a); end
const MODEL = "PREM without ocean (crust to the surface), isotropic Voigt mean, " * (QON ? "with Q_mu" : "elastic") * ", sphere flattened"
"anom(i, j, z in planes) = relative change of mu (nothing: PREM)"
function runBox(FF, HH, backend, n, steps; anom=nothing, kw...)
    f(z) = anom === nothing ? 1.0 : [1 + anom(i, j, z) for i in 1:n[1], j in 1:n[2]]; el(v) = v > 1; md = [Array{Float64}(undef, n..., nz) for _ in 1:3]; for k in 1:nz; q = f(k); for v in 1:3; md[v][:, :, k] .= node[k][v] * sc[v] .* (el(v) ? q : 1.0); end; end
    sg(d) = Dict{Int,Any}(k => ntuple(v -> el(v) ? g[v] .* f(k + 0.5) : g[v], length(g)) for (k, g) in d); sa(d) = Dict{Int,Any}(k => ntuple(v -> v < 11 ? g[v] .* f(k + 0.5) : g[v], length(g)) for (k, g) in d)
    at_ = QON ? (; relax=rx, mq=(q = zeros(n..., nz); for k in 1:nz; q[:, :, k] .= nq[k] .* f(k); end; q), gaps=sg(gapsQ), aniso=sa(anisoQ)) : nothing
    Base.invokelatest(layerMarch, FF, HH, md, steps; gaps=sg(gaps), aniso=sa(aniso), special=sort(unique(special)), atten=at_, backend, P=(0, 0, 0, 0), kw...)
end
torque(ix, iy, k, amp) = [[(CartesianIndex(ix + s * a, iy, k) => (0.0, s * w / 2h * amp, 0.0)) for s in (-1, 1), (a, w) in ((1, 8 / 12), (2, -1 / 12))]...; [(CartesianIndex(ix, iy + s * a, k) => (-s * w / 2h * amp, 0.0, 0.0)) for s in (-1, 1), (a, w) in ((1, 8 / 12), (2, -1 / 12))]...]
const Atorque = 1e6 * dt^2 / (rho0 * h^3)
