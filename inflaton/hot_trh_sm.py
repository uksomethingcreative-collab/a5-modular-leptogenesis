"""Hot fork, lower edge: lowest reheating temperature for thermal leptogenesis in the SM (non-supersymmetric) for case VIII
and V, same method as susy_dme/trh.py (instant reheating at T_RH, zero abundances at z_RH = M1/T_RH)."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','susy_dme')); sys.path.insert(0,os.path.join(H,'..','check','dme_check'))
import mssm_dme as S
from pts import hM
from scipy.optimize import brentq
OBS=6.12e-10
def eta(K,x,M1,z): h,m1,m2=hM(K,x,M1); return S.solve(h,[m1,m2],0,susy=False,zmin=z)
for K in ('VIII','V'):
    best=None
    for M1 in (3e10,5e10,8e10,1.2e11,2e11):
        if eta(K,0.1,M1,1e-3)<OBS: continue
        f=lambda l: np.log(max(eta(K,0.1,M1,np.exp(l)),1e-30)/OBS)
        try: z=np.exp(brentq(f,np.log(1e-3),np.log(30),xtol=0.03))
        except Exception: continue
        T=M1/z; print(K,'M1 %.1e  z_RH %.2f  T_RH %.2e'%(M1,z,T),flush=True)
        if best is None or T<best[1]: best=(M1,T)
    print(K,'SM lowest T_RH %.2e GeV at M1 %.1e'%(best[1],best[0]),flush=True)
