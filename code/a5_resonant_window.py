"""Degeneracy window for resonant leptogenesis: for each case (right ordering), the range of d=(M2-M1)/M1 with
eta_B >= 6.1e-10 in BOTH 2RESsp and 2RESmix, at M_light = 1e3, 1e4, 1e6 GeV. Also Gamma/M of the lighter state."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from a5_resonant import allc, order, basis, eta, obs, h_matrix
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
ds=np.logspace(-14,-2,25)
for k in order:
    c=allc[k]; sc,perm,conj,B,_=basis(c); row=[]
    for M in [1e3,1e4,1e6]:
        e1=np.array([eta('2RESsp',c,B,conj,M,d,right[k]) for d in ds]); e2=np.array([eta('2RESmix',c,B,conj,M,d,right[k]) for d in ds])
        ok=(e1>=obs)&(e2>=obs)
        ca,cs=h_matrix(c,B,conj,M,M); col=ca if right[k]=='atm' else cs
        G=np.vdot(col,col).real/(8*np.pi)
        row.append("M=%.0e: d %s  (Gamma/M %.0e)"%(M,("%.0e-%.0e"%(ds[ok].min(),ds[ok].max())) if ok.any() else "none",G))
    print("%-4s [%s lighter] "%(k,right[k])+" | ".join(row),flush=True)
