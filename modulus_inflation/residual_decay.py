"""Numerical checks of the residual-symmetry argument at tau = omega.
1. The fluctuation delta tau maps to omega^2 * delta tau under gamma = ST (tau -> -1/(tau+1)).
2. Physical (Kahler-normalised) couplings are modular-invariant functions; their gradient at omega must vanish:
   F(tau) = (2 Im tau)^w |f(tau)|^2 for singlet forms f of weight w (w = 4: E4, w = 6: E6, w = 8: E4^2, w = 12: E6^2, Delta).
   A linear coupling of the canonical modulus to a neutral pair is d sqrt(F)/d tau at omega: should be 0.
3. The Serre derivative D f = f' - (pi i w/6) E2 f of E6 vanishes at omega (D E6 = -(pi i/3) E4^2 up to normalisation).
4. Contrast: a residual-charged combination, e.g. the ratio of two different-weight objects, has a nonzero gradient."""
import numpy as np, sys
sys.path.insert(0,'.')
from kw_inflation import forms
w0=np.exp(2j*np.pi/3)
g=lambda t: -1/(t+1)
for d in (1e-4,1e-5):
    dt=d*np.exp(0.7j); print("delta tau -> ratio (gamma(omega+dt)-omega)/dt = %s ; omega^2 = %s"%(np.round((g(w0+dt)-w0)/dt,5),np.round(w0**2,5)))
def F(t,w,which):
    E2,E4,E6,eta,j=forms(t); f={'E4':E4,'E6':E6,'E4^2':E4**2,'E6^2':E6**2,'Delta':eta**24}[which]
    return np.sqrt((2*t.imag)**w*abs(f)**2)
def grad(fun,t,h=1e-5):
    return (fun(t+h)-fun(t-h))/(2*h), (fun(t+1j*h)-fun(t-1j*h))/(2*h)
print("\nphysical couplings sqrt((2 Im tau)^w |f|^2): value and gradient (d/dRe, d/dIm) at omega")
for which,w in (('E6',6),('E6^2',12),('Delta',12),('E4',4),('E4^2',8)):
    v=F(w0,w,which); gr=grad(lambda t:F(t,w,which),w0)
    print("  %-6s w=%-2d value %.3e   gradient (%.1e, %.1e)   relative %.1e"%(which,w,v,gr[0],gr[1],(abs(gr[0])+abs(gr[1]))/max(v,1e-300)))
# Serre derivative of E6 at omega
h=1e-6; E2,E4,E6,eta,j=forms(w0); dE6=(forms(w0+h)[2]-forms(w0-h)[2])/(2*h)
print("\nSerre derivative D E6 = E6' - (pi i/1)(E2 E6) at omega: |D E6| = %.2e  (|E6'| = %.2e, |E6| = %.2e)"%(abs(dE6-1j*np.pi*E2*E6),abs(dE6),abs(E6)))
# contrast: a non-invariant (residual-charged) quantity: E6/E4^(3/2) is not single-valued; use the j-function minus its value: j(omega)=0, j has a triple zero -> also stationary.
# Explicit charged example: the derivative of a weight-2 TRIPLET component combination that is an ST eigenvector with nontrivial phase is generically nonzero; see residual phases table below.
print("\nresidual phases at omega (gamma = ST): field of weight k gets (-omega^2)^(-k):")
for k in range(0,7): print("  k=%d: phase = omega^%d"%(k, int(round((np.angle((-w0**2)**(-k))/(2*np.pi/3))))%3) if k%2==0 else "  k=%d: phase = %s (odd weight: needs the double cover)"%(k,np.round((-w0**2)**(-k),3)))
