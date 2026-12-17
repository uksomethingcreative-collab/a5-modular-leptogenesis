"""Where do the sizes come from? Test the SO(10)/Pati-Salam relation for case VIII.
Assumption: the singular values of the Dirac matrix m_D = v [y_a Y_atm, y_s Y_sol] equal f * (y_c, y_t) at the scale mu
(f = 1 for a 10-dominated Dirac mass, f = 3 for the 126 Clebsch; the up-quark eigenvalue decouples with the absent third
heavy neutrino). With case VIII's fitted m_a and r (m_atm-term = y_a^2 v^2 / M_atm, m_sol-term = y_s^2 v^2 / M_sol) the seesaw then
PREDICTS M_atm and M_sol, and the density-matrix solver (SM, thermal bath, zero and thermal initial abundance) predicts eta_B.
Up-quark Yukawas from the validated SM running (preflight/king2018_running.py, measured inputs)."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__))
for d in ('code','preflight','susy_dme','check/dme_check'): sys.path.insert(0,os.path.join(H,'..',d))
import king2018_running as KR
from a5_cases import cases
import mssm_dme as S
from pts import hM
from scipy.optimize import brentq
c=cases['VIII']; a=np.array(c['Ya'],complex); s=np.array(c['Ys'],complex)
V=174.0; ma=c['ma']*1e-12; ms=c['r']*ma          # GeV
def yuk(mu):
    g,Yu,Yd,Ye,lH=KR.sm_up(mu); return Yu[0],Yu[1]
def solve_y(sv):   # find y_a, y_s >0 with singular values of [y_a a, y_s s] = sv (sorted) ; two branches
    out=[]
    for big in ('atm','sol'):
        def F(l):
            ya,ys=np.exp(l[0]),np.exp(l[1]); G=np.column_stack([ya*a,ys*s]); sg=np.sort(np.linalg.svd(G,compute_uv=False))
            return np.log(sg)-np.log(np.sort(sv))
        from scipy.optimize import fsolve
        l0=[np.log(sv[1]/np.linalg.norm(a)),np.log(sv[0]/np.linalg.norm(s))] if big=='atm' else [np.log(sv[0]/np.linalg.norm(a)),np.log(sv[1]/np.linalg.norm(s))]
        l,info,ier,msg=fsolve(F,l0,full_output=True)
        if ier==1 and np.max(np.abs(F(l)))<1e-8: out.append((big,np.exp(l[0]),np.exp(l[1])))
    return out
OBS=6.12e-10
for mu in (2e16,1e12):
    yt,yc=yuk(mu)
    for f in (1.0,3.0):
        for big,ya,ys in solve_y(f*np.array([yc,yt])):
            Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms; x=Ms/Ma; M1=min(Ma,Ms)
            line="mu %.0e  f=%g  y_t %.3f y_c %.2e | larger coupling on %-3s: M_atm %.1e  M_sol %.1e  x %.1e"%(mu,f,yt,yc,big,Ma,Ms,x)
            if M1>1e16: print(line,"  -> beyond GUT scale"); continue
            h,m1,m2=hM('VIII',x,M1)
            e0=S.solve(h,[m1,m2],0,susy=False); e1=S.solve(h,[m1,m2],1,susy=False)
            print(line,"| eta_B zero-start %+.2e (%.2f x obs), thermal %+.2e"%(e0,e0/OBS,e1))
