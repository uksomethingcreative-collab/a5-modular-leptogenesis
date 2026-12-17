"""Highest n_s the hilltop family reaches with r < 0.034, once N* is fixed by the expansion history (reheat_link.py),
for the lowest reheating temperature leptogenesis allows (1e10 GeV) and for instant reheating."""
import numpy as np, json
from reheat_link import solve_hill, Nstar
res={}
for T in (1e10,1e20):
    best=None
    for p in (3,4,6,8):
        for mu in np.arange(8,46,1.5):
            try:
                at,reh,_=solve_hill(p,mu); N,ns,r,V0,E=Nstar(at,reh,T)
            except Exception: continue
            if r<0.034 and (best is None or ns>best[2]): best=(p,mu,ns,r,N)
    res['%g'%T]=best; print("T_RH %s: best n_s %.4f at p=%d mu=%.1f (r %.4f, N* %.1f)"%('1e10' if T<1e19 else 'instant',best[2],best[0],best[1],best[3],best[4]),flush=True)
json.dump(res,open('max_ns.json','w'))
