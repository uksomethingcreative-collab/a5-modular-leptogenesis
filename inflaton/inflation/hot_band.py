"""Hot fork: if r is measured, how well does n_s pin the reheating temperature, given that the hill's exact shape (p) is
unknown? For each p and T_RH we find mu giving r = 0.03 (and 0.02), and report n_s."""
import numpy as np
from scipy.optimize import brentq
from reheat_link import solve_hill, Nstar
def ns_at(p,T,rt):
    def g(mu):
        at,reh,_=solve_hill(p,mu); N,ns,r,V0,E=Nstar(at,reh,T); return r-rt,ns
    lo,hi=(8.0,400.0)
    try: mu=brentq(lambda m:g(m)[0],lo,hi,xtol=0.05)
    except Exception: return None
    return g(mu)[1],mu
for rt in (0.03,0.02):
    for p in (4,6,8,16,64):
        row=[]
        for T in (1e10,1e12,1e14,1e20):
            v=ns_at(p,T,rt); row.append('%.4f'%v[0] if v else '  -   ')
        print('r=%.2f p=%-3d n_s at T_RH 1e10 / 1e12 / 1e14 / instant: %s'%(rt,p,'  '.join(row)),flush=True)
