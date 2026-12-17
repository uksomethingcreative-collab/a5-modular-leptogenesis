"""Check the strongly hierarchical spectra three ways: full 2-flavour-of-N density matrix, the same with the heavier N
decoupled from the dynamics (its loop contribution to eps_1 kept), and ULYSSES 2DME (independent code).
Case VIII, M1 = M_sol fixed, x = M_sol/M_atm scanned from 0.1 down to 1e-5."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__))
for d in ('refit','susy_dme','check/dme_check'): sys.path.insert(0,os.path.join(H,'..',d))
import mssm_dme as S
from pts import hM
from joint import etaB
for M1 in (1e10,7e10):
    for x in (0.1,0.03,1e-2,1e-3,1e-4,7e-5,1e-5):
        h,m1,m2=hM('VIII',x,M1)
        full=S.solve(h,[m1,m2],0,susy=False); dec=S.solve(h,[m1,m2],0,susy=False,decouple2=True)
        try: ul=etaB(np.asarray(h)[:,:2],m1,m2)
        except Exception as e: ul=float('nan')
        print("M1 %.0e x %-7g  full %+.3e  N2-decoupled %+.3e  ULYSSES %+.3e"%(M1,x,full,dec,ul),flush=True)
