"""Minimal reproduction: ULYSSES 3.0.2 EtaB_2BE2F omits eps_ee from the tau-perp (e+mu) source term.
Only numpy and ulysses are needed. Run: python repro2.py"""
import numpy as np, warnings, ulysses
warnings.filterwarnings("ignore")

Y = {'Y11_mag':1.8773854137e-03,'Y11_phs':2.4829361497, 'Y12_mag':3.3799419171e-03,'Y12_phs':2.9269818352,
     'Y21_mag':1.8773854137e-03,'Y21_phs':-2.7531131179,'Y22_mag':1.1056496234e-02,'Y22_phs':-0.0183338452,
     'Y31_mag':6.9522846529e-03,'Y31_phs':1.4357078427, 'Y32_mag':8.1766149912e-03,'Y32_phs':-1.2662256685,
     'Y13_mag':0.,'Y13_phs':0.,'Y23_mag':0.,'Y23_phs':0.,'Y33_mag':0.,'Y33_phs':0.}

def eta(model, M2):
    u = ulysses.selectModel(model, which_param='manual')
    u.setParams(dict(Y, m=-30., M1=11., M2=np.log10(M2), M3=18.5))
    return float(np.real(u.EtaB))

# The one-line fix: (eps1mm + eps1ee), (eps2mm + eps2ee) in rhs4, as already done in etab1BE2F.py (epsbb = epsee+epsmm)
import ulysses.etab2BE2F as m2
from numba import jit
orig = m2.fast_RHS
@jit
def fixed_RHS(y0,eps1tt,eps1mm,eps1ee,eps1tm,eps1te,eps1me,eps2tt,eps2mm,eps2ee,eps2tm,eps2te,eps2me,d1,d2,w1,w2,n1eq,n2eq,C):
    N1, N2, Ntt, Nbb = y0
    c1t,c1m,c1e,c2t,c2m,c2e = C
    c1tc=np.conjugate(c1t); c1mc=np.conjugate(c1m); c1ec=np.conjugate(c1e)
    c2tc=np.conjugate(c2t); c2mc=np.conjugate(c2m); c2ec=np.conjugate(c2e)
    rhs1 = -d1*(N1-n1eq)
    rhs2 = -d2*(N2-n2eq)
    rhs3 = eps1tt*d1*(N1-n1eq)+eps2tt*d2*(N2-n2eq)-0.5*w1*(2*c1t*c1tc*Ntt)-0.5*w2*(2*c2t*c2tc*Ntt)
    rhs4 = (eps1mm+eps1ee)*d1*(N1-n1eq)+(eps2mm+eps2ee)*d2*(N2-n2eq)-0.5*w1*(2*(c1m*c1mc+c1e*c1ec)*Nbb)-0.5*w2*(2*(c2m*c2mc+c2e*c2ec)*Nbb)
    return [rhs1, rhs2, rhs3, rhs4]

print("Test 1: N2 decoupled (M2 = 1e16 GeV); 2BE2F should reduce to 1BE2F")
print("  1BE2F             %+.4e" % eta('1BE2F', 1e16))
m2.fast_RHS = orig;      print("  2BE2F as shipped  %+.4e" % eta('2BE2F', 1e16))
m2.fast_RHS = fixed_RHS; print("  2BE2F with fix    %+.4e" % eta('2BE2F', 1e16))
print("Test 2: M2/M1 = 1/0.7")
m2.fast_RHS = orig;      print("  2BE2F as shipped  %+.4e" % eta('2BE2F', 1e11/0.7))
m2.fast_RHS = fixed_RHS; print("  2BE2F with fix    %+.4e" % eta('2BE2F', 1e11/0.7))
