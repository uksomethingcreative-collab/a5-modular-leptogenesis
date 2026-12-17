"""Hilltop-with-valley inflation V = V0 (1-(phi/mu)^p)^2 and Starobinsky, slow roll, reduced Planck units.
Number of e-folds computed in u = ln(phi) to handle the flat top; end of inflation at eps = 1 (nearest the valley)."""
import numpy as np, json
from scipy.integrate import quad
from scipy.optimize import brentq
def hill(p,mu):
    x=lambda f:(f/mu)**p
    V=lambda f:(1-x(f))**2
    dV=lambda f:-2*(1-x(f))*p*x(f)/f
    d2V=lambda f:2*(p*x(f)/f)**2-2*(1-x(f))*p*(p-1)*x(f)/f**2
    return V,dV,d2V
def predict(V,dV,d2V,mu,N):
    eps=lambda f:0.5*(dV(f)/V(f))**2
    g=np.linspace(1e-6*mu,mu*(1-1e-7),200001); e=np.array([eps(f) for f in g])
    idx=np.where((e[:-1]<1)&(e[1:]>=1))[0]
    if len(idx)==0: return None
    fe=brentq(lambda f:eps(f)-1,g[idx[0]],g[idx[0]+1])         # first crossing coming down from the top
    def Nof(fs):
        return quad(lambda u:-V(np.exp(u))/dV(np.exp(u))*np.exp(u),np.log(fs),np.log(fe),limit=500,epsabs=1e-10,epsrel=1e-10)[0]
    lo=1e-300**(1/1)
    a,b=np.log(fe)-1e-9,np.log(fe)
    # find phi_* by bisection in log space
    L,R=np.log(mu)-700,np.log(fe)-1e-12
    if Nof(np.exp(L))<N: return None
    us=brentq(lambda u:Nof(np.exp(u))-N,L,R,xtol=1e-12); fs=np.exp(us)
    ep,et=eps(fs),d2V(fs)/V(fs); return 1-6*ep+2*et,16*ep,fs
if __name__=="__main__":
    out={}
    for p in (2,4,6):
        for mu in (1,3,5,10,15,20,30,50,100):
            for N in (50,60):
                V,dV,d2V=hill(p,mu); res=predict(V,dV,d2V,mu,N)
                out[f"{p},{mu},{N}"]=res
                print(f"hilltop p={p} mu={mu:4} N={N}: "+("n_s %.4f  r %.2e"%res[:2] if res else "no slow roll"))
    s=np.sqrt(2/3)
    VS=lambda f:(1-np.exp(-s*f))**2; dVS=lambda f:2*(1-np.exp(-s*f))*s*np.exp(-s*f); d2VS=lambda f:2*(s*np.exp(-s*f))**2-2*(1-np.exp(-s*f))*s*s*np.exp(-s*f)
    for N in (50,60):
        eps=lambda f:0.5*(dVS(f)/VS(f))**2; fe=brentq(lambda f:eps(f)-1,0.05,5)
        fs=brentq(lambda f:quad(lambda x:VS(x)/dVS(x),fe,f)[0]-N,fe,40); ep,et=eps(fs),d2VS(fs)/VS(fs)
        out[f"star,{N}"]=(1-6*ep+2*et,16*ep,fs); print(f"Starobinsky N={N}: n_s {1-6*ep+2*et:.4f} r {16*ep:.2e}")
    json.dump(out,open('hilltop.json','w'))
