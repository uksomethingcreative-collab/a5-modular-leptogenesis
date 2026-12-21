"""Separate dark-energy modulus displaced from the de Sitter minimum at omega (modular potential, standard canonical
normalisation phi = x_arc/sqrt2 along the arc, phi = sqrt(3/2) ln(Im tau / Im omega) vertically). Thawing toward omega.
Reports (w0, wa) for a grid of A (eta_V = 1 + 1/(A-3) at omega) and initial displacement phi_i, for both directions."""
import sys, os, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','modulus_inflation'))
from kw_inflation import V, tau_x
from thaw import solve
w=np.exp(2j*np.pi/3); xw=np.sqrt(3)*np.log(np.sqrt(3))
def profile(A,direction):
    V0=V(w,A,0.0)
    if direction=='arc':   f=lambda p: V(tau_x(xw-np.sqrt(2)*abs(p)),A,0.0)/V0     # toward tau = i
    else:                  f=lambda p: V(w.real+1j*w.imag*np.exp(np.sqrt(2/3)*p),A,0.0)/V0   # up (p>0)
    fv=np.vectorize(f); h=1e-5; df=lambda p:(f(p+h)-f(p-h))/(2*h)
    return (lambda p: fv(p) if np.ndim(p) else f(p)),df
if __name__=="__main__":
    for A in (3.2,3.5,4.0,6.0):
        for d in ('arc','up'):
            U,dU=profile(A,d)
            row=[]
            for phi_i in (0.1,0.2,0.4,0.6,0.8):
                r=solve(U,dU,phi_i); row.append("phi_i %.1f: w0 %+.3f wa %+.3f"%(phi_i,r['w0'],r['wa']) if r else "phi_i %.1f: --"%phi_i)
            print("A %.1f (eta_V %.2f) %-3s | "%(A,1+1/(A-3),d)+" | ".join(row),flush=True)
