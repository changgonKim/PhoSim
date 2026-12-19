# offline copy of PhoSim v6.3.1 largeAngleScattering sampler (photonmanipulate.cpp:68-94), B=1mm C=1.3
import numpy as np
rng=np.random.default_rng(1); N=65536; L=40.0; C=1.3
a=np.arange(N)/N*L; p=a/(1+a*a)**((C+1)/2); cp=np.cumsum(p/p.sum())
def sample(cI,lam,b=1e-3,n=400000):
    out=[]
    while sum(len(o) for o in out)<n:
        idx=np.searchsorted(cp,rng.random(n)); r=idx/N*L*lam/b
        ph=2*np.pi*rng.random(n); arg=cI*cI-r*r-2*r*np.sqrt(1-cI*cI)*np.cos(ph)
        ok=arg>0; ct=np.sqrt(np.where(ok,arg,1))
        fac=(cI+ct)**2/(1+cI)**2*0.9*cI/ct
        acc=ok&(rng.random(n)<fac); out.append(r[acc])
    return np.concatenate(out)[:n]/4.848e-6
for lam in (200e-9,480e-9,1000e-9):
    s0=sample(1.0,lam); print(f"lambda {lam*1e9:.0f} nm: median kick (theta_I=0) {np.median(s0):.0f}\"")
    for th in (0,10,20,30):
        s=sample(np.cos(np.radians(th)),lam)
        q=[np.mean(s>x)/np.mean(s0>x) for x in (6.7,30,100,300,1000)]
        print(f"  theta_I {th:2d} deg: fraction x cos^2 = {np.cos(np.radians(th))**2:.3f}; P(>6.7,30,100,300,1000\") rel. to 0 deg: "+" ".join(f"{v:.3f}" for v in q))
