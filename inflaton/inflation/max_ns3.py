import numpy as np
from reheat_link import solve_hill, Nstar
for T in (1e10,1e20):
    for p in (24,40,64):
        best=None
        for mu in np.arange(60,8*p+1,p/4):
            try: at,reh,_=solve_hill(p,mu); N,ns,r,V0,E=Nstar(at,reh,T)
            except Exception: continue
            if r<0.034 and (best is None or ns>best[1]): best=(mu,ns,r,N)
        print('T %.0e p %d -> mu %.0f n_s %.4f r %.4f N %.1f'%(T,p,*best),flush=True)
