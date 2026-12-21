"""Fast grid version: can King-Wang modular hilltop inflation reach Planck n_s in the STANDARD normalisation (phi = x/sqrt2)?
Grid in phi from tau = i to omega; e-folds by cumulative trapezoid from the end of inflation; scan A and alpha."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from kw_inflation import Vx
XW=np.sqrt(3)*np.log(np.sqrt(3))
def ns_of(A,al,s=np.sqrt(2),Ns=(50,55,60),n=2500):
    phi=np.linspace(0,XW/s,n); h=phi[1]-phi[0]
    v=np.array([Vx(s*p,A,al) for p in phi]); v1=np.gradient(v,h); v2=np.gradient(v1,h)
    eps=0.5*(v1/v)**2; et=v2/v
    if np.any(v<=0): return None
    i=np.where(eps[5:]>=1)[0]; ie=i[0]+5 if len(i) else n-1
    integ=np.where(eps>0,1/np.sqrt(2*np.maximum(eps,1e-300)),0)
    Nback=np.concatenate([[0],np.cumsum(0.5*(integ[1:]+integ[:-1])*h)]); Nback=Nback[ie]-Nback   # e-folds before end
    out=[]
    for N in Ns:
        k=np.where((Nback[:ie]>=N))[0]
        if not len(k): out.append(np.nan); continue
        k=k[-1]; out.append(1-6*eps[k]+2*et[k])
    return out
print("validation, their convention (s=1), A 3.636 alpha -2.73e-3:",np.round(ns_of(3.636,-2.73e-3,s=1.0),4),"(paper/our earlier: 0.9620 0.9646 0.9661)")
print("standard, same point:",np.round(ns_of(3.636,-2.73e-3),4))
best=None
for al in (-2e-2,-1e-2,-5e-3,-2.73e-3,-1e-3,0.0,1e-3,3e-3,1e-2):
    for A in np.linspace(3.592,3.75,60):
        r=ns_of(A,al)
        if r is None or np.isnan(r[1]): continue
        if best is None or r[1]>best[0]: best=(r[1],A,al,r)
print("standard normalisation, best n_s(N=55) over A in [3.592,3.75], alpha in [-0.02,0.01]: %.4f at A %.4f alpha %.1e; N=50,55,60 -> %s"%(best[0],best[1],best[2],np.round(best[3],4)))
