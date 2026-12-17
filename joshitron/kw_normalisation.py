"""Check of King & Wang (2405.08924) kinetic normalisation.
From K = -3 log(2 Im tau), K_{tau taubar} = 3/(4 (Im tau)^2) and L_kin = K_{tau taubar} |d tau|^2 (standard: K = |Phi|^2 gives
canonical Phi = (a+ib)/sqrt2). Along their arc tau = exp(2i arctan(e^{x/sqrt3})): |d tau|/Im tau = dx/sqrt3, so L_kin = (dx)^2/4,
i.e. the canonical field is phi = x/sqrt2 (their Eq. 9 has prefactor 3 instead of 3/4, and then states (dx)^2/2).
Same check vertically: t = e^{-rho/sqrt3} gives L = (d rho)^2/4 -> canonical rho/sqrt2, matching the alpha-attractor
T = exp(-sqrt(2/3) phi) for K = -3 log(T + Tbar).
Here: n_s, r and the inflaton mass with (a) their x and (b) the standard phi = x/sqrt2, at their benchmark points, and the
best n_s reachable in the standard normalisation by retuning A and alpha."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
from kw_inflation import Vx
XW=np.sqrt(3)*np.log(np.sqrt(3))
def obs(A,al,N,s):          # s = dx/dphi: 1 = their convention, sqrt2 = standard
    def d(phi,h=1e-4):
        f=lambda p: Vx(s*p,A,al); v=f(phi); return v,(f(phi+h)-f(phi-h))/(2*h),(f(phi+h)-2*v+f(phi-h))/h**2
    eps=lambda p: 0.5*(d(p)[1]/d(p)[0])**2
    pw=XW/s; ps=np.linspace(1e-3/s,pw-1e-3/s,3000); e=np.array([eps(p) for p in ps]); i=np.where(e>=1)[0]
    pe=brentq(lambda p:eps(p)-1,ps[i[0]-1],ps[i[0]]) if len(i) else pw-1e-3
    Nof=lambda p: quad(lambda u:1/np.sqrt(2*eps(u)),p,pe,limit=400)[0]
    try: pst=brentq(lambda p:Nof(p)-N,1e-5,pe-1e-6)
    except ValueError: return None
    v,v1,v2=d(pst); ep=0.5*(v1/v)**2; et=v2/v; L4=24*np.pi**2*ep*2.1e-9/v
    vw,_,v2w=d(pw); return dict(ns=1-6*ep+2*et,r=16*ep,m_GeV=np.sqrt(abs(v2w)*L4)*2.435e18)
if __name__=="__main__":
    for A,al in [(3.618,0.0),(3.636,-2.73e-3)]:
        for N in (50,55,60):
            a=obs(A,al,N,1.0); b=obs(A,al,N,np.sqrt(2))
            fmt=lambda r: "--" if r is None else "n_s %.4f r %.1e m_omega %.2e GeV"%(r['ns'],r['r'],r['m_GeV'])
            print("A %.3f alpha %.2e N %d | their x: %s | standard: %s"%(A,al,N,fmt(a),fmt(b)),flush=True)
    print("\nStandard normalisation: best n_s by retuning (scan A near the tau=i saddle, alpha):")
    best=None
    for al in (0.0,-1e-3,-2.73e-3,-5e-3,-1e-2,1e-3,3e-3):
        for A in np.linspace(3.590,3.70,45):
            r=obs(A,al,55,np.sqrt(2))
            if r and (best is None or r['ns']>best[0]): best=(r['ns'],A,al,r)
    print("  best at N=55: n_s %.4f (A %.4f alpha %.1e, r %.1e, m_omega %.2e GeV)"%(best[0],best[1],best[2],best[3]['r'],best[3]['m_GeV']))
    for N in (50,60):
        r=obs(best[1],best[2],N,np.sqrt(2)); print("  same point N=%d: n_s %.4f"%(N,r['ns'] if r else float('nan')))
