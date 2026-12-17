import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mine import *
from fullrge import run_full
from scipy.optimize import brentq
M0=1e6; obs=6.1e-10
def eta_full(k,tb):
    h0=h0_of(k,M0); hL=h0.copy()
    for it in range(3):
        hM,dl=run_full(hL,M0,'MSSM',tb); hL=hL*(h0/hM)
    hM,dl=run_full(hL,M0,'MSSM',tb); Ms,ev,R=takagi2(dl,M0); return solve(hM@R,Ms[0],Ms[1],ev[1]-ev[0])
def eta_lo(k,tb):
    h0=h0_of(k,M0); hM,dl=rge_simple(h0,M0,'MSSM',tb); Ms,ev,R=takagi2(dl,M0); return solve(hM@R,Ms[0],Ms[1],ev[1]-ev[0])
for k in ['VIII','VII','V','III','I','IV']:
    lo=brentq(lambda t: eta_lo(k,t)-obs,2,60,xtol=0.05)
    fu=brentq(lambda t: eta_full(k,t)-obs,2,60,xtol=0.05)
    print("%-4s min tanb: LO const y_tau %.1f | full coupled running %.1f"%(k,lo,fu),flush=True)
# SM robustness: Lambda = 1.2e19, eps_osc x2
from mine import rge_simple
for k in ['VIII','II','IX']:
    h0=h0_of(k,M0)
    for lam in [2e16,1.2e19]:
        hM,dl=rge_simple(h0,M0,'SM',0,lam=lam); Ms,ev,R=takagi2(dl,M0); e=solve(hM@R,Ms[0],Ms[1],ev[1]-ev[0])
        print("SM %-4s Lambda %.1e eta %+.2e (x2 for eps_osc: %+.2e)"%(k,lam,e,2*e))
