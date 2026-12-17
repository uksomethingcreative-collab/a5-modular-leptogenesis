"""Can a FLAVOUR modulus (tau_l, tau_atm or tau_sol of case VIII) be the dark energy?
Case VIII's predictions need |u| <~ 1e-3 today (note 8.6). With K = -3 log(2 Im tau), a displacement u from the fixed point
(Poincare-disc coordinate) is phi = sqrt(6)|u| canonically, so phi_today <~ 2.4e-3 M_Pl. For each hilltop curvature, find the
initial value that ends at phi_today = 2.4e-3 and report 1 + w0, wa."""
import numpy as np
from thaw import solve, quad_hill
from scipy.optimize import brentq
PMAX=np.sqrt(6)*1e-3
print("phi_today cap = %.2e M_Pl (|u| = 1e-3)"%PMAX)
for eta in (-0.3,-1,-3,-10,-30):
    U,dU=quad_hill(eta)
    g=lambda lp: solve(U,dU,np.exp(lp))['phi_today']-PMAX
    try:
        lp=brentq(g,np.log(1e-12),np.log(PMAX)); r=solve(U,dU,np.exp(lp))
        print("eta_V %6.1f: phi_i %.2e -> phi_today %.2e | 1+w0 = %.1e, wa = %.1e, field moved %.1e since z=2"%(eta,np.exp(lp),r['phi_today'],1+r['w0'],r['wa'],r['phi_today']-r['phi_z2']))
    except Exception as e: print("eta_V",eta,"failed",e)
