"""Link inflation to leptogenesis through reheating. For the hilltop-with-valley potential V = V0 (1-(phi/mu)^p)^2 and
Starobinsky: the number of e-folds at the pivot k* = 0.05/Mpc follows from the expansion history (Planck 2018 X, eq. 47,
reduced Planck units, matter-like reheating w = 0):
  N* = 67 - ln(k*/a0H0) + 1/4 ln(V*^2/rho_end) + (1/12) ln(rho_th/rho_end) - (1/12) ln(g_th),  rho_th = pi^2/30 g T_RH^4
solved self-consistently with V* = 24 pi^2 eps* A_s (A_s = 2.1e-9). rho_end = 3/2 V(phi_end) (eps = 1).
Also: inflaton mass at the valley, m^2 = 2 p^2 V0 / mu^2, to see whether the inflaton can decay into the heavy neutrinos."""
import numpy as np, json
from scipy.integrate import quad
from scipy.optimize import brentq
from hilltop2 import hill
MPL=2.435e18; AS=2.1e-9; LNK=np.log(0.05/(67.4/299792.458))
def solve_hill(p,mu):
    V,dV,d2V=hill(p,mu); eps=lambda f:0.5*(dV(f)/V(f))**2
    g=np.linspace(1e-6*mu,mu*(1-1e-7),200001); e=np.array([eps(f) for f in g]); i=np.where((e[:-1]<1)&(e[1:]>=1))[0][0]
    fe=brentq(lambda f:eps(f)-1,g[i],g[i+1])
    Nof=lambda u:quad(lambda w:-V(np.exp(w))/dV(np.exp(w))*np.exp(w),u,np.log(fe),limit=500,epsabs=1e-10,epsrel=1e-10)[0]
    def at(N):
        us=brentq(lambda u:Nof(u)-N,np.log(mu)-700,np.log(fe)-1e-12,xtol=1e-12); fs=np.exp(us)
        return 1-6*eps(fs)+2*d2V(fs)/V(fs),16*eps(fs),eps(fs),V(fs)
    return at,V(fe)*1.5,lambda V0:np.sqrt(2*p**2*V0/mu**2)
def solve_star():
    s=np.sqrt(2/3); V=lambda f:(1-np.exp(-s*f))**2; dV=lambda f:2*(1-np.exp(-s*f))*s*np.exp(-s*f)
    d2V=lambda f:2*(s*np.exp(-s*f))**2-2*(1-np.exp(-s*f))*s*s*np.exp(-s*f); eps=lambda f:0.5*(dV(f)/V(f))**2
    fe=brentq(lambda f:eps(f)-1,0.05,5)
    def at(N):
        fs=brentq(lambda f:quad(lambda x:V(x)/dV(x),fe,f)[0]-N,fe,40); return 1-6*eps(fs)+2*d2V(fs)/V(fs),16*eps(fs),eps(fs),V(fs)
    return at,1.5*V(fe),lambda V0:np.sqrt(V0/3)*2*s/np.sqrt(2)   # m^2 = V'' at 0 = 2 s^2 V0 -> m = s sqrt(2 V0)
def Nstar(at,rend_hat,TRH,g=106.75):
    N=55.0
    for _ in range(40):
        ns,r,ep,Vh=at(N); V0=24*np.pi**2*ep*AS/Vh        # V0 in M^4 (V = V0 * Vhat)
        Vs=V0*Vh; rend=V0*rend_hat; rth=np.pi**2/30*g*(TRH/MPL)**4
        if rth>rend: rth=rend
        Nn=67-LNK+0.25*np.log(Vs**2/rend)+np.log(rth/rend)/12-np.log(g)/12
        if abs(Nn-N)<1e-4: break
        N=0.5*(N+Nn)
    ns,r,ep,Vh=at(N); V0=24*np.pi**2*ep*AS/Vh
    return N,ns,r,V0,(rend*MPL**4)**0.25
if __name__=="__main__":
    out={}
    models=[('Starobinsky',solve_star())]+[('hilltop p=%d mu=%g'%(p,mu),solve_hill(p,mu)) for p,mu in ((6,23),(6,30),(6,39),(4,23),(4,30),(4,39))]
    print("T_RH needed by leptogenesis: >= ~1e10 GeV (case VIII, the lowest).  Data: n_s = 0.9682 +- 0.0032 (CMB), ~0.973 with DESI; r < 0.034")
    for name,(at,reh,mass) in models:
        rows=[]
        for T in (1e10,1e12,1e14,'instant'):
            TT=1e20 if T=='instant' else T
            N,ns,r,V0,Eend=Nstar(at,reh,TT); m=mass(V0)*MPL
            rows.append(dict(T=T,N=N,ns=ns,r=r,m_inflaton=m,E_end=Eend))
            print("%-22s T_RH %-8s N* %.1f  n_s %.4f  r %.4f  m_inflaton %.1e GeV  V_end^1/4 %.1e GeV"%(name,('%.0e'%T if T!='instant' else 'instant'),N,ns,r,m,Eend))
        out[name]=rows
    json.dump(out,open('reheat_link.json','w'),indent=1,default=str)
