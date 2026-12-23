# largest eigenvalue of the time march in a small box, minus 1 (OPENBLAS_NUM_THREADS=1 julia --project=. dev/errorFWI/stages/stepH_growth.jl)
include("../lib/bootstrap.jl"); include("../lib/recipes.jl"); include("../lib/loadFlexOPT.jl"); include("../lib/sh2D.jl"); include("stepH_multi.jl")
function rho(N); a=[Matrix(m) for m in (N.sim.Ap,N.sim.A0,N.sim.Am)]; n=size(a[1],1); F=lu(a[1]); l=eigvals([-(F\a[2]) -(F\a[3]); Matrix(1.0LinearAlgebra.I,n,n) zeros(n,n)]); maximum(abs,l)-1; end
S=Setup(22.,22.,.1,15.,10.,[(5.,5.)],[(5.,5.)]); g(v)=fill(v,23,23)
for s in (:OPT5w,:OPT3w), (θ,sh) in ((10.,.37),(25.,.37),(25.,.71),(7.,.15)), th in (0.,6.0,1.0,.3), q in (2,3,4); f(a,b)=sind(θ)*(a-11)-cosd(θ)*(b-11-sh); D=lightDisc(efRecipe(N_EQ,s,N_Δ),S,1.0;C=H_C)
 N=th==0 ? nitscheSim(D,Function[f],[(μ=g(k.μ),ρ=g(k.ρ)) for k in (H_A,H_B)],s;opt=NOpt(q=q)) : nitscheSim(D,Function[f,(a,b)->f(a,b)-th],[(μ=g(k.μ),ρ=g(k.ρ)) for k in (H_A,H_L,H_B)],s;opt=NOpt(q=q)); println(@sprintf("rho %s θ %2.0f shift %.2f layer %.1f q %d  growth per step %.1e",s,θ,sh,th,q,rho(N))); flush(stdout); end
