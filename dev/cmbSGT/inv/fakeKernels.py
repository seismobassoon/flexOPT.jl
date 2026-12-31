# Made-up kernels and data (known pattern) to test invert.py without the SGTs:  python fakeKernels.py OUT; python invert.py OUT   (Claude, 31 Dec 2026)
import numpy as np, csv, sys
O=sys.argv[1]; r=np.random.default_rng(0); cells=[]
for la in np.arange(-90,88,3.):
    n=max(1,round(120*np.cos(np.radians(la+1.5)))); cells+=[(la,la+3,-180+360*j/n,-180+360*(j+1)/n) for j in range(n)]
cells=np.array(cells); nc=len(cells); np.savetxt(O+'/cells.csv',cells,delimiter=','); la=np.radians(cells[:,:2].mean(1)); lo=np.radians(cells[:,2:].mean(1)); X=np.stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)],1)
TW=np.arange(-46,7); T=np.arange(-34,13); rows=[];P=[]; mt=np.repeat([1.,.5,.2],nc)*(1+.8*np.sign(np.sin(6*np.tile(lo,3))*np.sin(6*np.tile(la,3)))); pul=np.exp(-.5*((T-1)/2.)**2)*((T>=-3)&(T<=10)); pul/=pul.sum()
u=lambda a,b:np.array([np.cos(np.radians(a))*np.cos(np.radians(b)),np.cos(np.radians(a))*np.sin(np.radians(b)),np.sin(np.radians(a))])
for ie,(a,b) in enumerate([(-7,128),(-22,-68),(36,-3)]):
    K=np.zeros((53,3*nc,60),np.float32,order='F')
    for t in range(60):
        while True:
            sa,sb=np.degrees(np.arcsin(r.uniform(-1,1))),r.uniform(-180,180); d=np.degrees(np.arccos(u(a,b)@u(sa,sb)))
            if 119<d<142: break
        for s in (u(a,b),u(sa,sb)):
            o=u(sa,sb) if s is not u(sa,sb) and np.allclose(s,u(a,b)) else u(a,b); dd=np.degrees(np.arccos(np.clip(X@s,-1,1))); td=np.degrees(np.arccos(np.clip(X@o,-1,1)))
            for l in range(3):
                t0=-18+dd*.5+np.abs(dd+td-d)*2.+4*l
                K[:,l*nc:(l+1)*nc,t]+=1e-5*np.exp(-.5*((TW[:,None]-t0)/1.5)**2)*(dd<30)*np.exp(-dd/20)
        nz=10**r.uniform(-4,-3); g=K[:,:,t]@mt; p=np.array([sum(g[list(TW).index(x-k)]*pul[list(T).index(k)] for k in range(-3,11) if x-k in TW) for x in T])+nz; p=p*r.gamma(6,1/6,47)
        rows.append(dict(event='e%d'%ie,id='x',dist=d,az=0,stlat=sa,stlon=sb,snr=10,noise=nz,n=2,evlat=a,evlon=b)); P.append(p)
    K.ravel('F').tofile(O+'/K_e%d.bin'%ie)
w=csv.DictWriter(open(O+'/data/traces.csv','w'),rows[0].keys()); w.writeheader(); w.writerows(rows); np.save(O+'/data/power.npy',np.array(P)); np.save(O+'/data/pulse.npy',np.array([pul]*3)); np.save(O+'/data/times.npy',T)
