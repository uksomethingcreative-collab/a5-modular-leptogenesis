"""Thawing hilltop quintessence around a fixed point: V = V0 (1 + eta_V phi^2/2 + c3 phi^3 + ...) with eta_V < 0 (M_Pl = 1, phi canonical).
Field frozen at phi_i deep in matter era; V0 tuned so Omega_DE = 0.6889 today (h=0.6766, Omega_r h^2 = 4.18e-5).
Outputs w(a); CPL fit (w0, wa) by least squares over 0.33 < a < 1 (z < 2, the DESI range), plus the field displacement today."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
OM0=0.3111; OR0=4.18e-5/0.6766**2
def evolve(etaV,phi_i,V0,N0=-9.0):
    # state: phi, dphi/dN ; rho in units of 3 H0^2 M_Pl^2 => H^2/H0^2 = rho_total / 1
    def rhs(N,y):
        phi,p=y; a=np.exp(N)
        V=V0*(1+0.5*etaV*phi**2); dV=V0*etaV*phi
        rhom=OM0*a**-3+OR0*a**-4
        H2=(rhom+V/3)/(1-p**2/6)                      # H^2/H0^2 with rho_phi = H^2 p^2/2 + V, all /3
        # dlnH/dN = -(3/2)(1+w_tot): rho_m w=0, rad w=1/3, phi
        # V in units of H0^2 M_Pl^2; rho~ = rho/(3H0^2): H2 = rho_m + rho_r + (H2 p^2/2 + V)/3
        dlnH=-1.5*(rhom+OR0*a**-4/3+H2*p**2/3)/H2
        return [p,-(3+dlnH)*p-dV/H2]
    s=solve_ivp(rhs,(N0,0.0),[phi_i,0.0],rtol=1e-10,atol=1e-13,dense_output=True)
    return s
def Ode_today(etaV,phi_i,V0):
    s=evolve(etaV,phi_i,V0); phi,p=s.y[:,-1]; V=V0*(1+0.5*etaV*phi**2)
    H2=(OM0+OR0+V/3)/(1-p**2/6); return (H2*p**2/2+V)/(3*H2)
def solve(etaV,phi_i):
    V0=brentq(lambda v: Ode_today(etaV,phi_i,v)-0.6889,0.2*3*0.6889,20*3*0.6889)
    s=evolve(etaV,phi_i,V0); a=np.linspace(1/3.0,1,300); N=np.log(a)
    phi,p=s.sol(N); V=V0*(1+0.5*etaV*phi**2); H2=(OM0*a**-3+OR0*a**-4+V/3)/(1-p**2/6)
    w=(H2*p**2/2-V)/(H2*p**2/2+V)
    X=np.column_stack([np.ones_like(a),1-a]); w0,wa=np.linalg.lstsq(X,w,rcond=None)[0]
    phi_z2=s.sol(np.log(1/3.0))[0]
    return dict(w0=w0,wa=wa,w_today=w[-1],phi_today=phi[-1],dphi_since_z2=phi[-1]-phi_z2,V0=V0)
if __name__=="__main__":
    # sanity: phi_i -> 0 gives LCDM
    print("LCDM limit:",solve(-1.0,1e-8))
    for etaV in (-0.5,-1.0,-2.0,-3.0,-5.0):
        for phi_i in (0.01,0.05,0.1,0.2,0.3,0.5):
            r=solve(etaV,phi_i)
            print("eta_V %5.1f phi_i %.2f -> w0 %+.3f wa %+.3f | phi_today %.3f, moved %.3f since z=2"%(etaV,phi_i,r['w0'],r['wa'],r['phi_today'],r['dphi_since_z2']),flush=True)
