"""Rebuild of King & Wang's modular invariant hilltop inflation (arXiv:2405.08924) to find the inflaton mass at tau = omega.
W = Lambda_W^3 Omega(S) H(tau)/eta^6,  K = K(S) - 3 log(2 Im tau).  With D_tau W / W = H'/H - (3i/2pi) G2hat (derived:
W'/W = H'/H - (i pi/2) E2,  K_tau = 3i/(2 Im tau),  G2hat = (pi^2/3) E2 - pi/Im tau), and K^{tau tau-bar} = (2 Im tau)^2/3:
  V = Lambda_V^4 / [(2 Im tau)^3 |eta|^12] * [ (2 Im tau)^2/3 |H' - (3i/2pi) G2hat H|^2 + (A - 3)|H|^2 ]
which reduces to their Eq. 7 for H = 1. H = 1 + alpha*delta, delta = (j/1728 - 1)^2, j' = -2 pi i j E6/E4.
Along the lower boundary: tau = exp(2i arctan(e^{x/sqrt3})), x canonical (their parametrisation); x = 0 is tau = i."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
def q_of(t): return np.exp(2j*np.pi*t)
def sig(n,k): return sum(d**k for d in range(1,n+1) if n%d==0)
NQ=60; S1=[sig(n,1) for n in range(1,NQ)]; S3=[sig(n,3) for n in range(1,NQ)]; S5=[sig(n,5) for n in range(1,NQ)]
def forms(t):
    q=q_of(t); qn=np.array([q**n for n in range(1,NQ)])
    E2=1-24*np.dot(S1,qn); E4=1+240*np.dot(S3,qn); E6=1-504*np.dot(S5,qn)
    eta=np.exp(2j*np.pi*t/24)*np.prod([1-q**n for n in range(1,NQ)])
    j=1728*E4**3/(E4**3-E6**2); return E2,E4,E6,eta,j
def V(t,A,alpha=0.0):
    E2,E4,E6,eta,j=forms(t); y=t.imag
    G2h=(np.pi**2/3)*E2-np.pi/y
    d=(j/1728-1)**2; H=1+alpha*d
    jp=-2j*np.pi*j*E6/E4 if abs(E4)>1e-12 else 0.0
    Hp=alpha*2*(j/1728-1)*jp/1728
    return (( (2*y)**2/3*abs(Hp-(3j/(2*np.pi))*G2h*H)**2 + (A-3)*abs(H)**2 )/((2*y)**3*abs(eta)**12)).real
def tau_x(x): return np.exp(2j*np.arctan(np.exp(x/np.sqrt(3))))
def Vx(x,A,alpha): return V(tau_x(x),A,alpha)
def derivs(x,A,alpha,h=1e-4):
    v0=Vx(x,A,alpha); vp=Vx(x+h,A,alpha); vm=Vx(x-h,A,alpha)
    return v0,(vp-vm)/(2*h),(vp-2*v0+vm)/h**2
def run(A,alpha,N=55):
    xw=np.sqrt(3)*np.log(np.sqrt(3))       # tau = omega
    eps=lambda x: 0.5*(derivs(x,A,alpha)[1]/derivs(x,A,alpha)[0])**2
    xs=np.linspace(1e-3,xw-1e-3,4000); e=np.array([eps(x) for x in xs]); i=np.where(e>=1)[0]
    xe=brentq(lambda x:eps(x)-1,xs[i[0]-1],xs[i[0]]) if len(i) else xw-1e-3
    Nof=lambda x: quad(lambda u:1/np.sqrt(2*eps(u)),x,xe,limit=400)[0]
    xs_=brentq(lambda x:Nof(x)-N,1e-4,xe-1e-6)
    v,v1,v2=derivs(xs_,A,alpha); ep=0.5*(v1/v)**2; et=v2/v
    ns=1-6*ep+2*et; r=16*ep
    L4=24*np.pi**2*ep*2.1e-9/v           # Lambda_V^4 in M_Pl^4 from A_s = V/(24 pi^2 eps)
    vw,_,v2w=derivs(xw,A,alpha); m=np.sqrt(abs(v2w)*L4)       # inflaton mass at omega, M_Pl units (canonical x)
    return dict(x_end=xe,x_star=xs_,ns=ns,r=r,LambdaV=L4**0.25,m_omega_GeV=m*2.435e18,V_omega=vw*L4,H_inf_GeV=np.sqrt(v*L4/3)*2.435e18)
if __name__=="__main__":
    print("check: V at tau=i is a saddle when A = 3.596 (dV/dx = 0 by symmetry, d2V ~ 0):", derivs(0.0,3.596,0.0)[2])
    for A,al in [(3.618,0.0),(3.636,-2.73e-3)]:
        for N in (50,55,60):
            res=run(A,al,N); print("A=%.3f alpha=%.2e N=%d:"%(A,al,N),{k:float('%.4g'%v) for k,v in res.items()})
