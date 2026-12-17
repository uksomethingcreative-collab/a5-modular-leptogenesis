"""Test the two reheating forks against current data.
Hot fork: thermal leptogenesis, T_RH >= 1e10 GeV (up to instant reheating).
Cool fork: inflaton-fed leptogenesis, T_RH between 3e6 (MSSM kinematic limit) and ~1e8 GeV.
For each T_RH we take the highest n_s the hilltop family reaches with r < 0.034 (steep-hill limit, p = 64) and
compare with n_s = 0.9682 +- 0.0032 (CMB: Planck+ACT+SPT+BK, arXiv:2512.10613) and 0.9728 +- 0.0029 (CMB+DESI DR2, same paper).
A future-sensitivity line assumes sigma(n_s) = 0.002 around each fork's own prediction."""
import numpy as np
from reheat_link import solve_hill, Nstar
DATA={'CMB':(0.9682,0.0032),'CMB+DESI':(0.9728,0.0029)}
def best(T):
    b=None
    for mu in np.arange(250,420,6.0):
        try: at,reh,_=solve_hill(64,mu); N,ns,r,V0,E=Nstar(at,reh,T)
        except Exception: continue
        if r<0.034 and (b is None or ns>b[0]): b=(ns,r,N,mu)
    return b
rows=[]
for fork,T in [('cool',3e6),('cool',1e7),('cool',1e8),('hot',1e10),('hot',1e13),('hot','instant')]:
    TT=1e20 if T=='instant' else T; ns,r,N,mu=best(TT)
    t={k:(v[0]-ns)/v[1] for k,v in DATA.items()}
    rows.append((fork,T,ns,r,N)); print("%-4s T_RH %-8s best n_s %.4f (r %.3f, N* %.1f)  low by: CMB %.1f sigma, CMB+DESI %.1f sigma"%(fork,('%.0e'%T if T!='instant' else 'instant'),ns,r,N,t['CMB'],t['CMB+DESI']),flush=True)
hot=max(x[2] for x in rows if x[0]=='hot'); cool=max(x[2] for x in rows if x[0]=='cool')
print("separation between the forks' best n_s: %.4f = %.1f sigma at sigma(n_s)=0.002"%(hot-cool,(hot-cool)/0.002))
