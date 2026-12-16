"""For each case: low-scale s12 vs tan(beta) in the MSSM, and the tan(beta) range compatible with JUNO
(0.3036 +- 0.0064) at 1 and 2 sigma, for Lambda = 1e11 and 2e16 GeV. Also the JUNO-final view (+-0.0020, illustrative)."""
import sys, os, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from rg_running import allc, order, basis, mnu, angles, run_m, eps
tbs=np.arange(2,61,1.0)
J0,sJ=0.3036,0.0064
print("case  s12(no run) | Lambda=1e11: tanb allowed at 1s / 2s | Lambda=2e16: 1s / 2s | s12 at tanb=50 (GUT)")
for k in order:
    c=allc[k]; sc,perm,conj,B,_=basis(c); m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
    s0=angles(mm)[0]; out=[]
    for Lam in [1e11,2e16]:
        s=np.array([angles(run_m(mm,eps('MSSM',t,Lam)))[0] for t in tbs])
        for n in [1,2]:
            ok=np.abs(s-J0)<=n*sJ
            out.append("none" if not ok.any() else ("%d-%d"%(tbs[ok].min(),tbs[ok].max()) if not (ok.all()) else "all"))
    s50=angles(run_m(mm,eps('MSSM',50,2e16)))[0]
    print("%-4s %.4f      | %-9s / %-9s | %-9s / %-9s | %.4f"%(k,s0,*out,s50))
