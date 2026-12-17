import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mine import *
from fullrge import run_full
def eta_from(hM,dl,M0):
    Ms,ev,R=takagi2(dl,M0); hm=hM@R
    A=np.conj(hm.T)@hm; G=A[0,0].real/(8*np.pi)
    return solve(hm,Ms[0],Ms[1],ev[1]-ev[0]), (ev[1]-ev[0])/M0/G, abs(R[0,0])**2
M0=1e6
for model,tb in [('MSSM',10),('MSSM',30),('MSSM',50),('SM',0)]:
  print("==",model,tb)
  for k in ['I','III','VIII','II','VI','IX']:
    h0=h0_of(k,M0)
    eLO=eta_from(*rge_simple(h0,M0,model,tb),M0)
    eLOlow=eta_from(*rge_simple(h0,M0,model,tb,hinit_is_low=True),M0)
    # (b) A5 at Lambda, overall rescale so |h(M0)|_F = |h0|_F
    s=1.0
    for it in range(3):
        hM,dl=run_full(s*h0,M0,model,tb); s*=np.linalg.norm(h0)/np.linalg.norm(hM)
    eB=eta_from(hM,dl,M0)
    # (c) fit at low scale: iterate h(Lam) so that h(M0)=h0
    hL=h0.copy()
    for it in range(4):
        hM,dl=run_full(hL,M0,model,tb); corr=np.linalg.norm(hM-h0)/np.linalg.norm(h0)
        # linear correction: hL <- hL + (h0 - hM) scaled by row-wise ratio
        hL=hL*(h0/hM)
    hM,dl=run_full(hL,M0,model,tb); eC=eta_from(hM,dl,M0); res=np.linalg.norm(hM-h0)/np.linalg.norm(h0)
    hM2,dl2=run_full(hL,M0,model,tb,hhh=False); eC0=eta_from(hM2,dl2,M0)
    print("%-4s LO(h(Lam)=h0) %+.3e d/G %.1f | LO(h(M0)=h0) %+.3e | full,A5@Lam %+.3e d/G %.1f | full,fit@low %+.3e d/G %.1f (resid %.0e) | same w/o hh+h %+.3e"%(
        k,eLO[0],eLO[1],eLOlow[0],eB[0],eB[1],eC[0],eC[1],res,eC0[0]))
