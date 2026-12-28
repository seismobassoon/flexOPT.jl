# ARGS: position of the interface in its cell, N, weights, γ, q
include("nitscheInduction.jl"); 
t0=time(); S=inductionSchemes(); println("schemes ",round(time()-t0),"s maxdeg ",S.cut.maxDegree); flush(stdout)
n=(5,5,9); a=4.5; m=fill(0.7,n); p=prepared(S.rec,[ones(n),m]); println("self check ",flexOPT.cutCellSelfCheck(S.cut,p,[ones(n),m],CartesianIndex(3,3,5)))
t=@elapsed (Q=nitscheInduction(S,n,a,1.0,320.0)); println("assemblage ",round(t),"s")
Np=prod(n); X=[(i-1.,j-1.,k-1.) for i in 1:n[1],j in 1:n[2],k in 1:n[3]][:]; c=320.
u1=vcat(zeros(3Np),[x[3]-a for x in X]); u2=vcat(zeros(3Np),[(x[3]-a)/c for x in X]); r=Q.FM*vcat(u1,u2)
inn=[1<i<5&&1<j<5&&1<k<9 for i in 1:5,j in 1:5,k in 1:9][:]; sel(f,s)=findall(inn).+(f-1)*Np.+(s-1)*4Np
for s in 1:2,f in (3,4); println("statique cote $s eq $f ",extrema(r[sel(f,s)])); end
v=vcat(u1,u2)
