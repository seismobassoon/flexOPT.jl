# 3-D fields across a tilted sea/rock interface (x320): Nitsche-OPT inside a box, against emg3d.
# The outer four layers of nodes take A and Ψ from emg3d; the inside is solved here and compared.
#   julia compare_emg3d.jl <θ> <coarse steps, in units of 1/128 of the emg3d box, "6 4"> <file:cells> [<file:cells> ...]
include("plane.jl")
θ = deg2rad(parse(Float64, ARGS[1])); Hs = parse.(Int, split(ARGS[2])); C = 320.0; mrock = 1e-4; HALF = 24; PIN = 4
nv = (-sin(θ), 0.0, cos(θ)); S = tiltedSchemes()
refs = map(ARGS[3:end]) do a
    f, c = split(a, ":"); n = parse(Int, c); F = permutedims(reshape(reinterpret(ComplexF64, read(f)), n+1, n+1, n+1, 4), (3, 2, 1, 4)); (String(split(f, "/")[end]), 128 ÷ n, F)
end
for h in Hs
    nc = 2HALF ÷ h + 1 + 2PIN; o = 64 - HALF - PIN*h; pos(i) = o + (i-1)*h; n = (nc, nc); nh = nc*nc; N3 = nh*nc
    d0 = (nv[1]*(64 - o) + nv[3]*((θ == 0 ? 66.0 : 65.3) - o))/h; ms = (mrock*h^2, mrock*C*h^2)
    Q = nitscheTilted(S, n, planeInterface(nv, d0), ms...; ny=nc); lin = LinearIndices((nc, nc, nc))                 # unknown order (x, z, y)
    below = [nv[1]*(i-1) + nv[3]*(k-1) - d0 <= 0 for i in 1:nc, k in 1:nc, j in 1:nc]; pin = [min(i-1, nc-i, k-1, nc-k, j-1, nc-j) < PIN for i in 1:nc, k in 1:nc, j in 1:nc]
    n1 = [p + (j-1)*nh for p in Q.i1, j in 1:nc][:]; n2 = [p + (j-1)*nh for p in Q.i2, j in 1:nc][:]
    idx = vcat([n1 .+ f*N3 for f in 0:3]..., [n2 .+ f*N3 for f in 0:3]...); P = pin[mod1.(idx, N3)]; fr = .!P; B = Q.K + im*Q.M; t = @elapsed (Fac = lu(B[fr, fr]))
    # the same box with σ at the nodes (one field everywhere)
    m3 = [below[i, k, j] ? ms[1] : ms[2] for i in 1:nc, j in 1:nc, k in 1:nc]; Np = N3; L3 = LinearIndices((nc, nc, nc)); pr = [L3[i, j, k] for i in 1:nc, k in 1:nc, j in 1:nc][:]
    ord = vcat([pr .+ f*Np for f in 0:3]...); as(m, ν) = byField(prepared(S.rec, [ν, m]).A_unknown, Np, 4)[ord, ord]
    Bn = as(zeros(nc, nc, nc), ones(nc, nc, nc)) + im*as(m3, zeros(nc, nc, nc)); Pn = repeat(pin[:], 4); fn = .!Pn; Fn = lu(Bn[fn, fn])
    Ulast = nothing                                      # give the finest reference first: the next ones are compared to it
    for (name, step, F) in refs
        (h % step == 0 && o % step == 0) || continue
        g(p) = (p ÷ step) + 1; U = vcat([[F[g(pos(i)), g(pos(j)), g(pos(k)), f]/(f == 4 ? h : 1) for i in 1:nc, k in 1:nc, j in 1:nc][:] for f in 1:4]...)
        x = U[idx]; x[fr] = Fac \ (-(B[fr, P]*x[P])); e1 = zeros(ComplexF64, 4N3); e2 = copy(e1); l = 4length(n1); e1[idx[1:l]] = (x - U[idx])[1:l]; e2[idx[l+1:end]] = (x - U[idx])[l+1:end]
        y = copy(U); y[fn] = Fn \ (-(Bn[fn, Pn]*y[Pn])); en = y - U
        function field(u, side)                          # E on the free edges inside one side, (values, positions)
            v = ComplexF64[]
            for I in CartesianIndices((nc, nc, nc)), (δ, f) in ((CartesianIndex(1,0,0), 0), (CartesianIndex(0,0,1), 1), (CartesianIndex(0,1,0), 2))
                K = I + δ; checkbounds(Bool, lin, K) || continue; p, q = lin[I], lin[K]; (side[p] && side[q] && !(pin[p] && pin[q])) || continue
                push!(v, u[q + 3N3] - u[p + 3N3] + (u[p + f*N3] + u[q + f*N3])/2); end
            v
        end
        r(e, side) = (a = field(e, side); b = field(U, side); (100norm(a)/norm(b), 100maximum(abs, a)/maximum(abs, b)))
        isnothing(Ulast) ? (Ulast = U) : (dU = U - Ulast; @printf("  h=%d %s contre la reference la plus fine : roche %.2f %% (max %.2f), mer %.2f %% (max %.2f)\n", h, name, r(dU, below)..., r(dU, .!below)...))
        if haskey(ENV, "PROFILE")                        # vertical profile of E_z at the centre: z, side, reference, Nitsche, nodal
            c = (nc+1) ÷ 2; open(ENV["PROFILE"] * "_h$h.txt", "w") do io
                for k in PIN+1:nc-PIN-1
                    p, q = lin[c, k, c], lin[c, k+1, c]; below[p] == below[q] || continue; E(u) = u[q + 3N3] - u[p + 3N3] + (u[p + N3] + u[q + N3])/2
                    side = below[p]; w = U + (side ? e1 : e2); println(io, join((pos(k) + h/2, Int(side), reim(E(U))..., reim(E(w))..., reim(E(y))...), " ")); end; end
        end
        q1, q2, s1, s2 = r(e1, below), r(e2, .!below), r(en, below), r(en, .!below)
        @printf("emg3d theta=%.0f h=%d (%d^3 noeuds libres, LU %.0f s) ref %s : Nitsche roche %.2f %% (max %.2f), mer %.2f %% (max %.2f) ; sigma aux noeuds roche %.2f %% (max %.2f), mer %.2f %% (max %.2f)\n",
            rad2deg(θ), h, nc-2PIN, t, name, q1..., q2..., s1..., s2...); flush(stdout)
    end
end
