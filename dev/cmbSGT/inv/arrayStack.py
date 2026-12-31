# Stacks of the Warramunga array for three Andean earthquakes of 2010, precursor repeatability against the noise: python arrayStack.py (on stella)
import numpy as np, csv
O="/gpfs/scratch/nobuaki/cmb_inv/2010pkp"; W=list(csv.DictReader(open(O+"/data/waves.csv"))); w=np.fromfile(O+"/data/waves.bin",np.float32).reshape(len(W),601); t=-40+.1*np.arange(601)
g=np.arange(-36,8,.1); B={}
for e in ("20100304T223926","20100712T001121","20100523T224652"):
    j=[k for k,r in enumerate(W) if r["event"]==e and r["id"].split(".")[1][:2] in("WB","WR","WC") and r["id"].startswith("AU.") and r["id"].split(".")[1]!="WRKA"]
    ref=np.array([np.interp(float(W[k]["shift"])+g,t,w[k]) for k in j]); ref/=np.sqrt((ref[:,(g>-2)&(g<4)]**2).sum(1,keepdims=True))
    s=np.mean(ref,0); lag=[]                                            # align on PKIKP
    m=np.where((g>-3)&(g<5))[0]
    for i in range(len(j)): c=[(ref[i][m+l]*s[m]).sum() for l in range(-8,9)]; lag.append(int(np.argmax(c))-8)
    b=np.mean([np.roll(x,-l) for x,l in zip(ref,lag)],0); B[e]=b
    q=lambda a,c:b[(g>=a)&(g<c)].std()/np.abs(b).max()*100
    print(e,len(j),"channels, beam rms in % of the PKIKP peak, 4 s windows:",*[f"{a}:{q(a,a+4):.2f}" for a in range(-35,-4,4)])
k=list(B); a0,b0=-16,-5; m=np.where((g>=a0)&(g<b0))[0]
def cc(x,y): x=x-x.mean(); y=y-y.mean(); return x@y/np.sqrt((x@x)*(y@y))
for i in range(3):
    for j in range(i+1,3):
        x,y=B[k[i]],B[k[j]]; p=np.where((g>-3)&(g<5))[0]; L=int(np.argmax([cc(x[p],y[p+l]) for l in range(-8,9)]))-8
        real=cc(x[m],y[m+L]); best=max(cc(x[m],y[m+L+l]) for l in range(-5,6))
        null=[max(cc(x[m],y[m-s+l]) for l in range(-5,6)) for s in range(110,195,5)]+[max(cc(y[m],x[m-s+l]) for l in range(-5,6)) for s in range(110,195,5)]
        n0=[cc(x[m],y[m-s]) for s in range(110,195)]+[cc(y[m],x[m-s]) for s in range(110,195)]
        print(k[i],k[j],f"PKIKP lag {L*.1:+.1f} s, cc {cc(x[p],y[p+L]):+.2f}; precursor -16..-5 s: cc {real:+.2f} (null sd {np.std(n0):.2f}, max {np.max(n0):+.2f}); best within 0.5 s {best:+.2f} (null mean {np.mean(null):+.2f}, max {np.max(null):+.2f})")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f,a=plt.subplots(figsize=(12,5))
for i,e in enumerate(k): z=B[e]/np.abs(B[e]).max(); a.plot(g,-2.2*i+z,"0.6",lw=.7); a.plot(g[g<-3.5],-2.2*i+np.clip(20*z[g<-3.5],-1.05,1.05),"k",lw=1); a.text(-36,-2.2*i+.8,f"{e}  (black: x20 before -3.5 s)",fontsize=9)
a.axvspan(-20,-3.5,color="orange",alpha=.15); a.set_yticks([]); a.set_xlabel("time from the PKIKP peak (s)"); a.set_title("Warramunga array stacks aligned on PKIKP, 0.5-1 Hz; the upper two earthquakes have the same focus"); f.tight_layout(); f.savefig(O+"/figures_waveform_gradient_coherence/10_warramunga_stacks.png",dpi=140)
