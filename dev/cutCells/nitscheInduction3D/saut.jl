# Flat sea/rock jump (x320), same columns as tests/vti.jl: vertical current imposed by Ψ, horizontal current by A_x.
# julia saut.jl <position in the cell> <weights> <γ> <q> <"9 17">        exact solutions, error in %
include("nitscheInduction.jl")
arg(i, d) = length(ARGS) >= i ? ARGS[i] : d
zi = parse(Float64, arg(1, "0.5")); w = Symbol(arg(2, "harmonic")); γ = parse(Float64, arg(3, "10")); q = parse(Int, arg(4, "2"))
Ns = parse.(Int, split(arg(5, "9 17"))); C = 320.0; S = inductionSchemes()

"Solve one column (no lateral variation): exact values imposed on the bottom and top nodes, lateral nodes = copies."
function column(Q, U1, U2, J)            # U1, U2: exact fields (n3 × 4) of the lower and upper side ; J (n3 × 4)
    n = Q.n; nh = n[1]*n[2]; Np = prod(n); lay(F, idx) = vcat([repeat(F[idx, f], inner=nh) for f in 1:4]...)
    x = ComplexF64.(vcat(lay(U1, Q.i1), lay(U2, Q.i2))); b = Q.R*vcat(lay(J, 1:n[3]), lay(J, 1:n[3])) .+ 0im
    B = Q.K + im*Q.M; nT = length(x); imposed = falses(nT); copyrow = falses(nT); I = Int[]; JJ = Int[]; V = Float64[]
    LI = LinearIndices((n[1], n[2])); off = 0
    for idx in (Q.i1, Q.i2)
        for f in 1:4, (kk, k) in enumerate(idx), j in 1:n[2], i in 1:n[1]
            p = off + (f-1)*nh*length(idx) + (kk-1)*nh + LI[i, j]
            if k == 1 || k == n[3]; imposed[p] = true
            elseif i in (1, n[1]) || j in (1, n[2])
                copyrow[p] = true; append!(I, (p, p)); append!(JJ, (p, p - LI[i, j] + LI[clamp(i,2,n[1]-1), clamp(j,2,n[2]-1)])); append!(V, (1.0, -1.0))
            end
        end
        off += 4nh*length(idx)
    end
    B = Diagonal(ComplexF64.(.!copyrow))*B + sparse(I, JJ, V, nT, nT); b[copyrow] .= 0; f = .!imposed
    x[f] = B[f, f] \ (b[f] - B[f, imposed]*x[imposed])
    pick(o, idx) = ComplexF64[x[o + (g-1)*nh*length(idx) + (kk-1)*nh + LI[3, 3]] for kk in eachindex(idx), g in 1:4]
    pick(0, Q.i1), pick(4nh*length(Q.i1), Q.i2)
end

# ---- curved exact solution through the jump: i m (A_z + ∂_zΨ) = G(z) = cos κz, A_z smooth ; forces J_z, J_4
for N in Ns
    a = (N-1)/2 + zi; H = 8/(N-1); s0 = 0.004*H^2; κ = 0.6H; z = 0:N-1.0; amp = parse(Float64, get(ENV, "AMP", "0.2"))/s0
    Q = nitscheInduction(S, (5, 5, N), a, s0, s0*C; γ, weights=w, q)
    Az = amp .* cos.(κ .* z .+ 0.5); IA = amp/κ .* (sin.(κ .* z .+ 0.5) .- sin(κ*a + 0.5)); IG = (sin.(κ .* z) .- sin(κ*a)) ./ κ
    side(m) = (U = zeros(ComplexF64, N, 4); U[:,3] = Az; U[:,4] = IG ./ (im*m) .- IA; U); U1, U2 = side(s0), side(s0*C)
    J = zeros(N, 4); J[:,3] = κ^2 .* Az .+ cos.(κ .* z); J[:,4] = κ .* sin.(κ .* z); x1, x2 = column(Q, U1, U2, J)
    cur(x, U, idx, m) = maximum(abs, im*m .* (diff(x[:,4]-U[idx,4]) .+ (x[1:end-1,3]-U[idx[1:end-1],3] .+ x[2:end,3]-U[idx[2:end],3])./2))
    @printf("courbe a=%.2f N=%2d %s gamma=%g q=%d : courant vertical roche %.3f %%, mer %.3f %% ; A_z %.3f %%\n", zi, N, w, γ, q,
        100cur(x1, U1, Q.i1, s0), 100cur(x2, U2, Q.i2, s0*C), 100max(maximum(abs, x1[:,3]-Az[Q.i1]), maximum(abs, x2[:,3]-Az[Q.i2]))/max(amp, 0.2/s0)); flush(stdout)
end
get(ENV, "COURBE_SEUL", "0") == "1" && exit()

for N in Ns, fac in parse.(Float64, split(arg(6, "1 0.1 0.001")))
    a = (N-1)/2 + zi; H = 8/(N-1); s0 = 0.004*fac*H^2; z = 0:N-1.0
    Q = nitscheInduction(S, (5, 5, N), a, s0, s0*C; γ, weights=w, q)
    U1 = zeros(ComplexF64, N, 4); U2 = copy(U1); U1[:,4] = z ./ (im*s0); U2[:,4] = (a .+ (z .- a)./C) ./ (im*s0)
    J = zeros(N, 4); J[:,3] .= 1; x1, x2 = column(Q, U1, U2, J)
    ev = abs((x1[3,4]-x1[2,4])*im*s0 + im*s0*(x1[3,3]+x1[2,3])/2 - 1)
    es = abs((x2[end-1,4]-x2[end-2,4])*im*s0*C + im*s0*C*(x2[end-1,3]+x2[end-2,3])/2 - 1); az = max(maximum(abs, x1[:,3]), maximum(abs, x2[:,3]))*s0
    k1 = sqrt(im*s0); k2 = sqrt(im*s0*C); fill!(U1, 0); fill!(U2, 0); U1[:,1] = cosh.(k1 .* z)
    U2[:,1] = cosh(k1*a) .* cosh.(k2 .* (z .- a)) .+ k1/k2*sinh(k1*a) .* sinh.(k2 .* (z .- a))
    y1, y2 = column(Q, U1, U2, zeros(N, 4)); e = vcat(y1[:,1]-U1[Q.i1,1], y2[:,1]-U2[Q.i2,1])
    eh = maximum(abs, e)/max(maximum(abs, U1[Q.i1,1]), maximum(abs, U2[Q.i2,1]))
    @printf("a=%.2f N=%2d omega x%.3f %s gamma=%g q=%d : vertical roche %.1e %%, mer %.1e %%, A_z parasite %.1e %% ; horizontal %.3f %%\n", zi, N, fac, w, γ, q, 100ev, 100es, 100az, 100eh); flush(stdout)
end
