"""Minimum tan(beta) for radiative resonant leptogenesis (eta_B scales as y_tau^2 ~ 1+tan^2 b, checked: ratio 8.8 vs 8.9
between tanb 30 and 10), combined with the JUNO + RG-running window from note Table 5 (Lambda = 2e16, 1 sigma)."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from radiative_resonant import allc, order, basis, h_matrix, run, takagi, eta_res, obs
juno={'I':(25,51),'II':(2,32),'III':(2,32),'IV':(2,41),'V':(31,56),'VI':(2,41),'VII':(2,50),'VIII':(2,29),'IX':(2,48)}
print("case  eta(tanb=10, M0=1e6)  sign   min tanb   JUNO 1s window (GUT)   combined")
for k in order:
    c=allc[k]; sc,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,1e6,1e6); h0=np.column_stack([ca,cs])
    h,M=run(h0,1e6,'MSSM',10); m,V=takagi(M); i=np.argsort(m); m=m[i]; V=V[:,i]; e=eta_res(h@V,m[0],m[1])
    if e>0:
        tmin=np.sqrt(max(obs/e*101-1,0)); lo,hi=juno[k]; L=max(tmin,lo)
        comb=("%.0f-%d"%(L,hi)) if L<=hi else "none"
        print("%-4s  %+.2e              +      %5.1f      %d-%d                  %s"%(k,e,tmin,lo,hi,comb))
    else:
        print("%-4s  %+.2e              -      (wrong sign at every tan b)                  excluded in this scenario"%(k,e))
