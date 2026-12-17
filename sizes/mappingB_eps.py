"""Mapping B with the top-family RHN kept: CP asymmetry of N_sol (the decaying one) including the N_3 loop, vs mapping A's N_sol.
Top column along the charged-lepton tau direction (the best-CKM direction found in ps_tests.py). Also light-mass contamination."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from ps_tests import *
for K in ('VIII','V'):
    c,atm,sol=cols(K); na,ns=rawnorm(K); ma=c['ma']*1e-12; ms=c['r']*ma
    # mapping A reference (f_c=3, f_t=1)
    wa,ws=up_weights(atm,sol,True,[yc,yt]); ya,ys=wa/na,3*ws/ns; Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms
    h,m1,m2=hM(K,Ms/Ma,Ms); eA=S.eps_matrix(h[:,:2],[m1,m2],0,False); print("%s mapping A: eps(N_sol) trace %.2e, max flavour %.2e"%(K,np.trace(eA).real,np.max(np.abs(np.diag(eA)))))
    wa,ws=up_weights(atm,sol,False,[yu,yc])
    for fc in (1,3):
        ya,ys=wa/na,fc*ws/ns; Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms
        h,m1,m2=hM(K,Ms/Ma,min(Ma,Ms))          # col0 = atm (lighter), col1 = sol
        for M3 in (1e15,1e16,5e16):
            h3=np.zeros((3,3),complex); h3[:,:2]=h[:,:2]; h3[:,2]=yt*np.array([0,0,1])
            e=S.eps_matrix(h3,[m1,m2,M3],1,False)
            print("  B f_c=%d M_sol %.1e M3 %.0e: eps(N_sol) trace %+.2e  max flavour %.2e | contamination (y_t v)^2/M3 = %.2f meV"%(
                fc,m2,M3,np.trace(e).real,np.max(np.abs(np.diag(e))),(yt*V)**2/M3*1e12))
