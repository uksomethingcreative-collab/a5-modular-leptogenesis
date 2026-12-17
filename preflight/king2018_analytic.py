"""Diagnose the factor ~3.6 between ULYSSES and King et al. 2018: apply their analytic two-flavour recipe
(eps_alpha from the standard 1-loop formula; K_alpha = |h_a1|^2 v^2/(M1 m*), m* = 1.08e-3 eV; flavours tau and e+mu;
kappa(K) = 2/(z_B K)(1 - exp(-z_B K/2)), z_B = 2 + 4 K^0.13 exp(-2.5/K); N_in=0 approximated by the strong-washout form;
Y_B = (12/37) * Y_N^eq * sum eps_a kappa_a, Y_N^eq = 135 zeta(3)/(4 pi^4 g*), g*=106.75) and compare with ULYSSES."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,os.path.join(H,'..','code'))
from king2018 import cases, eta, v
import ulysses
from scipy.special import zeta
mstar=1.08e-3*1e-9   # GeV
YNeq=135*zeta(3)/(4*np.pi**4*106.75)
def zB(K): return 2+4*K**0.13*np.exp(-2.5/K)
def kap(K): return 2/(zB(K)*K)*(1-np.exp(-zB(K)*K/2))
def eps_std(h,M1,M2,a):   # N1 decays, flavour a, hierarchical SM 1-loop (Covi et al.), sign: eps>0 = more leptons
    hh=np.conj(h.T)@h; x=(M2/M1)**2
    f=np.sqrt(x)*(1+1/(1-x)-(1+x)*np.log1p(1/x))   # log1p: avoids round-off at large M2/M1 (was 4% off for A1)
    g=1/(1-x)
    t1=np.imag(np.conj(h[a,0])*h[a,1]*hh[0,1])*f + np.imag(np.conj(h[a,0])*h[a,1]*hh[1,0])*g
    return t1/(8*np.pi*hh[0,0].real)
for k,c in cases.items():
    h=c['lam'](c['a'],c['b']); M1,M2=c['M']
    K=[abs(h[i,0])**2*v**2/(M1*mstar) for i in range(3)]
    e=[eps_std(h,M1,M2,i) for i in range(3)]
    Ktau,Kemu=K[2],K[0]+K[1]; etau,eemu=e[2],e[0]+e[1]
    YB=-(12/37)*YNeq*(etau*kap(Ktau)+eemu*kap(Kemu))   # their sign convention: positive Y_B from negative lepton asymmetry
    YB_abs=(12/37)*YNeq*abs(etau*kap(Ktau)+eemu*kap(Kemu))
    eu=eta('2BE2F',h,M1,M2)
    print("%s: K_tau %.1f K_emu %.1f | eps_tau %+.2e eps_emu %+.2e | analytic |Y_B| %.3f  ULYSSES 2BE2F |Y_B| %.3f  published %.3f (x1e-10)"%(
        k,Ktau,Kemu,etau,eemu,YB_abs*1e10,abs(eu)/7.04e-10,c['YB']))
