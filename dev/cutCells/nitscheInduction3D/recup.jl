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

# ---- where the sea current error comes from: pointwise difference, Ampère, or weak average of the current (rows of M)
configs = [(; eval(Meta.parse("(; " * c * ")"))...) for c in split(get(ENV, "CONF", "follow=true;follow=false,matched=false"), ";")]
for conf in configs, N in Ns, amp0 in (0.2, 0.0)
    a = (N-1)/2 + zi; H = 8/(N-1); s0 = 0.004*H^2; κ = 0.6H; z = 0:N-1.0; amp = amp0/s0
    Q = nitscheInduction(S, (5, 5, N), a, s0, s0*C; γ, weights=w, conf...)
    Az = amp .* cos.(κ .* z .+ 0.5); IA = amp/κ .* (sin.(κ .* z .+ 0.5) .- sin(κ*a + 0.5)); IG = (sin.(κ .* z) .- sin(κ*a)) ./ κ
    side(m) = (U = zeros(ComplexF64, N, 4); U[:,3] = Az; U[:,4] = IG ./ (im*m) .- IA; U); U1, U2 = side(s0), side(s0*C)
    J = zeros(N, 4); J[:,3] = κ^2 .* Az .+ cos.(κ .* z); J[:,4] = κ .* sin.(κ .* z); x1, x2 = column(Q, U1, U2, J)
    lay(F, idx) = vcat([repeat(F[idx, f], inner=25) for f in 1:4]...)
    full(x) = vcat([repeat(x[:, f], inner=25) for f in 1:4]...)
    cw = im*Q.M*vcat(full(x1), full(x2)); G = zeros(N, 4); G[:,3] = cos.(κ .* z); g = Q.R*vcat(lay(G, 1:N), lay(G, 1:N)); g1 = Q.R*vcat(lay(one.(G), 1:N), lay(one.(G), 1:N))
    n1 = length(Q.i1); n2 = length(Q.i2); r1 = [2*25*n1 + (k-1)*25 + 13 for k in 2:n1]; r2 = [100n1 + 2*25*n2 + (k-1)*25 + 13 for k in 1:n2-1]
    cx = im*Q.M*vcat(lay(U1, Q.i1), lay(U2, Q.i2))                       # consistency error: exact nodal values in M
    pw(x, U, idx, m) = maximum(abs, im*m .* (diff(x[:,4]-U[idx,4]) .+ (x[1:end-1,3]-U[idx[1:end-1],3] .+ x[2:end,3]-U[idx[2:end],3])./2))
    @printf("recup %s ",conf); @printf(" a=%.2f N=%2d m_mer*A_z=%.1f : points mer %.2f %% ; moyenne faible roche %.3f %%, mer %.3f %% ; solution exacte dans M, mer %.3f %%\n", zi, N, amp0*C,
        100pw(x2, U2, Q.i2, s0*C), 100maximum(abs, (cw-g)[r1])/maximum(abs, g1[r1]), 100maximum(abs, (cw-g)[r2])/maximum(abs, g1[r2]), 100maximum(abs, (cx-g)[r2])/maximum(abs, g1[r2])); flush(stdout)
end
