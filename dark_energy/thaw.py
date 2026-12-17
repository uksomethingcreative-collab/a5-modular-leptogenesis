"""General thawing solver: V = V0 * U(phi), U(0) = 1 at the fixed point, phi canonical (M_Pl = 1). Planck-like background
(Omega_m 0.3111, h 0.6766). V0 tuned to Omega_DE = 0.6889 today. CPL (w0, wa) fitted over z < 2."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
OM0=0.3111; OR0=4.18e-5/0.6766**2
def evolve(U,dU,phi_i,V0,N0=-9.0):
    def rhs(N,y):
        phi,p=y; a=np.exp(N); V=V0*U(phi); rhom=OM0*a**-3+OR0*a**-4
        H2=(rhom+V/3)/(1-p**2/6); dlnH=-1.5*(rhom+OR0*a**-4/3+H2*p**2/3)/H2
        return [p,-(3+dlnH)*p-V0*dU(phi)/H2]
    return solve_ivp(rhs,(N0,0.0),[phi_i,0.0],rtol=1e-10,atol=1e-14,dense_output=True)
def Ode(U,dU,phi_i,V0):
    s=evolve(U,dU,phi_i,V0); phi,p=s.y[:,-1]; V=V0*U(phi); H2=(OM0+OR0+V/3)/(1-p**2/6)
    return (H2*p**2/2+V)/(3*H2) if H2>0 and np.isfinite(H2) else -1
def solve(U,dU,phi_i):
    f=lambda v: Ode(U,dU,phi_i,v)-0.6889
    grid=np.geomspace(0.3,60,40); vals=[f(v) for v in grid]
    for k in range(len(grid)-1):
        if vals[k]<0<vals[k+1] or vals[k]>0>vals[k+1]: V0=brentq(f,grid[k],grid[k+1]); break
    else: return None
    s=evolve(U,dU,phi_i,V0); a=np.linspace(1/3,1,300); N=np.log(a); phi,p=s.sol(N)
    V=V0*U(phi); H2=(OM0*a**-3+OR0*a**-4+V/3)/(1-p**2/6); w=(H2*p**2/2-V)/(H2*p**2/2+V)
    w0,wa=np.linalg.lstsq(np.column_stack([np.ones_like(a),1-a]),w,rcond=None)[0]
    return dict(w0=w0,wa=wa,phi_today=phi[-1],phi_z2=phi[0],V0=V0)
def quad_hill(eta): return (lambda x:1+0.5*eta*x**2),(lambda x:eta*x)
