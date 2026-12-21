"""A separate dark-energy modulus at the fixed point omega, with King-Wang-type modular invariant potential
V = Lambda^4 [ (2y)^2/3 |H' - (3i/2pi) G2hat H|^2 + (A-3)|H|^2 ] / [(2y)^3 |eta|^12],  H = 1 + alpha (j/1728 - 1)^2.
At omega: G2hat = 0, j = j' = 0, so V(omega) = Lambda^4 (A-3)|1+alpha|^2/[...] -> de Sitter for A > 3.
eta_V = V''/V in canonical units (K = -3 log 2Im tau). Z3 at omega makes the Hessian isotropic: checked with a second direction."""
import sys, os, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','modulus_inflation'))
from kw_inflation import V, derivs
w=np.exp(2j*np.pi/3); xw=np.sqrt(3)*np.log(np.sqrt(3))
def eta_arc(A,al): v,_,v2=derivs(xw,A,al,h=1e-3); return v2/v, v
def eta_vert(A,al,h=1e-4):   # tau = omega + i t : canonical d phi = sqrt(3/2) dt / Im tau
    f=lambda t: V(w+1j*t,A,al); y=w.imag; dphi=np.sqrt(1.5)*h/y
    return (f(h)-2*f(0)+f(-h))/dphi**2/f(0)
print("isotropy check (arc vs vertical direction):")
for A,al in [(3.5,0.0),(4.0,0.0),(3.2,0.5)]:
    print("  A %.1f alpha %.1f: eta_arc %.4f eta_vert %.4f"%(A,al,eta_arc(A,al)[0],eta_vert(A,al)))
print("\neta_V at omega over the parameter plane (dS requires A > 3):")
As=[3.05,3.2,3.5,4,5,7,10]; als=[-0.9,-0.5,-0.2,0,0.2,0.5,1,2]
print("alpha\\A "+"".join("%8.2f"%A for A in As))
for al in als: print("%7.2f "%al+"".join("%8.2f"%eta_arc(A,al)[0] for A in As))
