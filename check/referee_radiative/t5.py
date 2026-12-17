import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mine import *
def setup(k,M0=1e6,tb=30,h0=None):
    if h0 is None: h0=h0_of(k,M0)
    hM,dl=rge_simple(h0,M0,'MSSM',tb); Ms,ev,R=takagi2(dl,M0); return hM@R,Ms,ev
def oneflav(h,Ms,ev):
    # one-flavour: project all onto single direction: sum eps over flavours, P=1
    eps=eps_pu(h,Ms[0],Ms[1],ev[1]-ev[0]).sum(axis=1)
    hh=np.zeros((3,2),complex); A=np.conj(h.T)@h
    # build fake h with all weight in e-row but keep A_ii; eps computed separately -> custom solve
    from scipy.special import kve
    r12=lambda x: kve(1,x)/kve(2,x)
    K=np.array([A[i,i].real*v**2/Ms[i]/mstar for i in range(2)]); r=Ms[1]/Ms[0]
    neq=lambda x: 3/8*x**2*kn(2,x) if x<500 else 0.0
    def rhs(lz,y):
        z=np.exp(lz); D=[K[0]*z*r12(z),K[1]*z*r**2*r12(r*z)]; W=[K[0]/4*z**3*kn(1,z),K[1]*r/4*(r*z)**3*kn(1,r*z)]
        ne=[neq(z),neq(r*z)]
        return z*np.array([-D[0]*(y[0]-ne[0]),-D[1]*(y[1]-ne[1]),sum(eps[i]*D[i]*(y[i]-ne[i])-W[i]*y[2] for i in range(2))])
    s=solve_ivp(rhs,[np.log(1e-3),np.log(1e3)],np.zeros(3),method='LSODA',rtol=1e-9,atol=1e-14)
    return 0.013*s.y[2,-1]
for k in order:
    h,Ms,ev=setup(k)
    e,parts,eps,K,P=solve(h,Ms[0],Ms[1],ev[1]-ev[0],ret_parts=True)
    Ka=(K[:,None]*P).sum(0)
    ks=[solve(h,Ms[0],Ms[1],ev[1]-ev[0],Kscale=x) for x in (0.25,0.5,2.0)]
    print("%-4s eta %+.2e | eta_a(e,mu,tau)x1e9 %s | K_a %s | sum_ia eps %+.2e eps_e/sum %+.2f | 1-flavour %+.2e | Kx0.25/0.5/2: %+.1e %+.1e %+.1e"%(
      k,e,np.array2string(parts*1e9,precision=1),np.round(Ka,1),eps.sum(),eps[:,0].sum()/eps.sum(),oneflav(h,Ms,ev),*ks))
