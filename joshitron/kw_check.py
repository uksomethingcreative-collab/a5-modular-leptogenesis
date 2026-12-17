import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from kw_inflation import Vx, derivs
print("d2V/dx2 at tau=i, A=3.596 (should be ~0):", derivs(0.0,3.596,0.0)[2], " A=3.618:", derivs(0.0,3.618,0.0)[2])
xw=np.sqrt(3)*np.log(np.sqrt(3))
def obs(A,alpha,N,s):   # canonical phi = s*x
    eps=lambda x: 0.5*(derivs(x,A,alpha)[1]/derivs(x,A,alpha)[0])**2/s**2
    Nof=lambda x: quad(lambda u:s/np.sqrt(2*eps(u))*1.0,x,xw-0.05,limit=400)[0]  # dN = dphi/sqrt(2 eps) = s dx/sqrt(2eps)
    xs=brentq(lambda x:Nof(x)-N,1e-5,xw-0.06)
    v,v1,v2=derivs(xs,A,alpha); ep=0.5*(v1/v)**2/s**2; et=v2/v/s**2
    return 1-6*ep+2*et,16*ep
for s in (1.0,np.sqrt(2),1/np.sqrt(2)):
    print("s=%.3f  minimal A=3.618 N=60: n_s %.4f r %.2e   | modified A=3.636 alpha=-2.73e-3 N=55: n_s %.4f r %.2e"%(s,*obs(3.618,0,60,s),*obs(3.636,-2.73e-3,55,s)))
print("paper: minimal n_s ~0.9556, r ~5.9e-6 (their Eqs. 22-23 at N=60); modified best fit n_s ~0.966, r ~1e-6")
