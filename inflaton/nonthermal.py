"""Inflaton-fed (non-thermal) leptogenesis for case VIII. The inflaton (m_phi ~ 2.2e13 GeV, wide hilltop; 1.8e13 Starobinsky,
inflation/reheat_link.py) decays with branching ratio BR into pairs of the lighter heavy neutrino N1, instantaneously at T_RH:
  Y_N1 = n/s = 2 BR (3/4) T_RH/m_phi   (rho_phi = m_phi n_phi = 3/4 s T_RH).
Converted to the solver's photon normalisation (s/n_gamma = pi^4 g*/(45 zeta3)); in the MSSM split equally between N and N~.
The density-matrix evolution (susy_dme/mssm_dme.py) then starts at z_RH = M1/T_RH with that N1 abundance, N2 = 0, zero
asymmetry, and the bath in equilibrium, so inverse decays, washout and thermal production are all included.
For each M1 we find the lowest T_RH giving eta_B = 6.12e-10 with BR = 1 (eta scales with BR when washout is weak)."""
import sys, os, numpy as np, json, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','susy_dme')); sys.path.insert(0,os.path.join(H,'..','check','dme_check'))
import mssm_dme as S
from pts import hM
from scipy.optimize import brentq
OBS=6.12e-10; MPHI=2.2e13; Z3=1.2020569
def eta(K,x,M1,TRH,susy,BR=1.0,tb=10.0):
    h,m1,m2=hM(K,x,M1); g=228.75 if susy else 106.75
    Y=1.5*BR*TRH/MPHI; N=Y*np.pi**4*g/(45*Z3); per=N/2 if susy else N
    zr=M1/TRH
    return S.solve(h,[m1,m2],0,susy=susy,tanb=tb,zmin=zr,zmax=max(1e3,60*zr),N0=[per,0.0])
def eps1(K,x,M1):
    h,m1,m2=hM(K,x,M1); return float(np.real(np.trace(S.eps_matrix(np.asarray(h)[:,:2],[m1,m2],0,False))))
if __name__=="__main__":
    susy=sys.argv[1]=='susy'; out=[]
    for M1 in (1e10,3e10,1e11,3e11,1e12,3e12):
        f=lambda lt: np.log(max(eta('VIII',0.1,M1,np.exp(lt),susy),1e-30)/OBS)
        lo,hi=np.log(M1*1e-7),np.log(M1/3)
        try:
            flo,fhi=f(lo),f(hi)
            T=np.exp(brentq(f,lo,hi,xtol=0.05)) if flo<0<fhi else None
        except Exception as e: T=None
        e1=eps1('VIII',0.1,M1); rec=dict(M1=M1,eps1=e1,TRHmin=T)
        if T: rec['eta_at_M1_over_10']=eta('VIII',0.1,M1,M1/10,susy)
        out.append(rec); print(('MSSM' if susy else 'SM  '),'M1 %.0e  eps1 %+.2e  lowest T_RH %s'%(M1,e1,'%.2e GeV (M1/T_RH = %.0f)'%(T,M1/T) if T else 'none below M1/3'),flush=True)
    json.dump(out,open(os.path.join(H,'nonthermal_%s.json'%('susy' if susy else 'sm')),'w'),default=float)
