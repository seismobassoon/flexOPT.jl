# Step I3 -- cost of the proposed FWI (8 sources, T = 4.6 s, 10 iterations, one process) from the measured pieces (stepI cost, stepI gradient). Run from the repository root.
import csv,glob
O='dev/errorFWI/outputs/stepI/'
R=[r for f in glob.glob(O+'cost_*.csv') for r in csv.DictReader(open(f))]
g={('CONVcons','cond'):2.6,('CONVcons','none'):2.6,('OPT3w','none'):6.3,('OPT3w','cond'):6.3,('OPT3w','ref'):8.6,('OPT5w','cond'):7.0,('OPT5w','ref'):19.6}
nz={('CONVcons','cond'):.051,('CONVcons','none'):.051,('OPT3w','none'):.487,('OPT3w','cond'):.487,('OPT3w','ref'):1.094,('OPT5w','cond'):1.277,('OPT5w','ref'):3.817}   # millions of nonzeros at 12.5 m
con={('OPT5w','cond'):6.95}   # s per frequency, one thread, 12.5 m (stepI jacobian); 4.8 for the others, 18.1 at 6.25 m measured for OPT3
NF=53                          # frequencies up to 3 f0, period 1.25 T
IT={('CONVcons','cond'):18,('CONVcons','none'):74,('OPT3w','none'):49,('OPT3w','cond'):5,('OPT3w','ref'):5,('OPT5w','cond'):5,('OPT5w','ref'):5}   # small box, common rule 1e-5 (stepI hessian); OPT5 + Nitsche assumed
out=[]
for r in R:
    h=float(r['h_m']); q=12.5/h; n=(int(r['steps'])-1)*1.25; k=(r['scheme'],r['kind'])
    ms=float(r['forward_ms_per_step'])+float(r['adjoint_ms_per_step'])+g[k]*q*q
    a=float(r['assembly_s'])+float(r['lu_s']); it=(8*n*ms/1e3+a)/60
    mem=float(r['field_GB'])*1.25+float(r['lu_GB'])+36*3*16e-3*nz[k]*q*q   # field + LU + 36 colours of dA (upper bound)
    jac=(n*(8*float(r['forward_ms_per_step'])+42*float(r['adjoint_ms_per_step'])+50*2.5*q*q)/1e3+NF*con.get(k,4.8)*q*q+2*a)/60   # 8 marches + 42 adjoint marches + transforms + contraction
    out.append(dict(scheme=k[0],kind=k[1],h_m=h,march_and_adjoint_one_source_min=round(n*ms/6e4,2),gradient_8_sources_min=round(it,1),iterations_small_box=IT[k],fwi_h=round(it*(IT[k]+1)/60,1),memory_one_source_GB=round(mem,1),own_J_min=round(jac,0),linearised_J_h=round(483*8*n*float(r['forward_ms_per_step'])/3.6e6,1)))
for o in sorted(out,key=lambda o:(-o['h_m'],o['scheme'],o['kind'])): print(o)
w=csv.DictWriter(open(O+'estimate_fwi.csv','w'),out[0].keys()); w.writeheader(); w.writerows(out)
