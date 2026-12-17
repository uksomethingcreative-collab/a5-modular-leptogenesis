"""Variants of my solver with deliberate bugs, to show the ULYSSES comparison would have caught them."""
from pts import *; import mydme, numpy as np
from mydme import *
from scipy.integrate import solve_ivp
yt=MTAU/V; ym=MMU/V; Hc=1.66*np.sqrt(GSTAR)
ft=485e-10/(8e-3*yt**2/Hc); fm=1.7e-10/(8e-3*ym**2/Hc)
def solve_mut(h,M,init,mut):
    h=np.asarray(h,complex)[:,:2]; M=np.asarray(M,float)[:2]; hh=h.conj().T@h
    Kp=[(hh[i,i].real*V**2/M[i])/MSTAR for i in range(2)]; r=[M[i]/M[0] for i in range(2)]
    eps=[eps_matrix(h,M,i) for i in range(2)]
    P=[np.outer(h[:,i],h[:,i].conj())/hh[i,i].real for i in range(2)]
    if mut=='conj_eps_offdiag': eps=[e.T.copy() for e in eps]
    if mut=='conj_P': P=[p.T.copy() for p in P]
    if mut=='no_eps_offdiag': eps=[np.diag(np.diag(e)) for e in eps]
    if mut=='no_eps_ee': eps=[e-np.diag([e[0,0],0,0]) for e in eps]
    if mut=='no_eps2': eps=[eps[0],0*eps[1]]
    if mut=='no_W2': Kw=[Kp[0],0]
    else: Kw=Kp
    gt=485e-10*MPL/M[0]; gm=1.7e-10*MPL/M[0]
    if mut=='no_mu': gm=0
    if mut=='half_tau': gt*=0.5
    wf=1.0 if mut=='no_half' else 0.5
    It=np.diag([0,0,1.]).astype(complex); Im_=np.diag([0,1.,0]).astype(complex)
    Neq=lambda i,z: 3/8*(r[i]*z)**2*K2(r[i]*z)
    D=lambda i,z: Kp[i]*r[i]**2*z*K1(r[i]*z)/K2(r[i]*z)
    W=lambda i,z: Kw[i]*r[i]/4*(r[i]*z)**3*K1(r[i]*z)
    c=lambda A,B: A@B-B@A
    def rhs(z,y):
        N=y[:2]; n=(y[2:11]+1j*y[11:20]).reshape(3,3); dN=np.zeros(2); dn=np.zeros((3,3),complex)
        for i in range(2):
            dN[i]=-D(i,z)*(N[i]-Neq(i,z)); dn+=eps[i]*D(i,z)*(N[i]-Neq(i,z))-wf*W(i,z)*(P[i]@n+n@P[i])
        dn-=gt*c(It,c(It,n))+gm*c(Im_,c(Im_,n))
        return np.concatenate([dN,dn.real.ravel(),dn.imag.ravel()])
    y0=np.zeros(20)
    if init: y0[0]=Neq(0,1e-3); y0[1]=Neq(1,1e-3)
    s=solve_ivp(rhs,(1e-3,1e3),y0,method='Radau',rtol=1e-9,atol=1e-14)
    n=(s.y[2:11,-1]).reshape(3,3); return 0.013*np.trace(n)
import json; R={(r['K'],round(r['x'],3),r['init']):r['uly'] for r in json.load(open('results.json'))}
muts=['none','conj_eps_offdiag','conj_P','no_eps_offdiag','no_eps_ee','no_eps2','no_W2','no_half','no_mu','half_tau']
print("point            "+" ".join("%16s"%m for m in muts))
for K,x,Ml,init in PTS:
    h,M1,M2=hM(K,x,Ml); u=R[(K,round(x,3),init)]
    print("%-5s %-5.3g i=%d  "%(K,x,init)+" ".join("%16.4f"%(solve_mut(h,[M1,M2],init,m)/u) for m in muts),flush=True)
