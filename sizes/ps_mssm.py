"""Mapping A in the MSSM (SUSY Pati-Salam breaks near 1e16 GeV, so the heavy-N scales are reachable).
GUT-scale y_t, y_c from 2510.01312 (M_SUSY = 3 TeV, mu = 2e16): tanb=10: y_t 0.4947, y_c 1.39e-3. Dirac mass f*y*v_u, v_u = 174 sinb.
h passed in the SM normalisation (m_D/174), as mssm_dme.solve expects."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from ps_tests import *
tb=10.0; sb=np.sin(np.arctan(tb)); YT,YC=0.4947,1.39e-3
for K in ('VIII','V','VI','VII'):
    c,atm,sol=cols(K); na,ns=rawnorm(K); ma=c['ma']*1e-12; ms=c['r']*ma
    wa,ws=up_weights(atm,sol,True,[YC*sb,YT*sb])
    for fc in (1,3):
        ya,ys=wa/na,fc*ws/ns; Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms
        h,m1,m2=hM(K,Ms/Ma,min(Ma,Ms))
        e0=S.solve(h,[m1,m2],0,susy=True,tanb=tb)/OBS; e1=S.solve(h,[m1,m2],1,susy=True,tanb=tb)/OBS
        print("%-4s MSSM tanb=10 f_c=%d: M_sol %.1e M_atm %.1e (f_t=1) | eta_B/obs zero %+.2f thermal %+.2f"%(K,fc,Ms,Ma,e0,e1),flush=True)
