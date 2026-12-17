import numpy as np, sys
from reheat_link import solve_hill, Nstar
for T in (1e10,1e20):
    best=None
    for p in (8,12,16,24,40):
        for mu in np.arange(30,121,4.0):
            try: at,reh,_=solve_hill(p,mu); N,ns,r,V0,E=Nstar(at,reh,T)
            except Exception: continue
            if r<0.034 and (best is None or ns>best[2]): best=(p,mu,ns,r,N)
    print(T,"p,mu,ns,r,N =",best,flush=True)
