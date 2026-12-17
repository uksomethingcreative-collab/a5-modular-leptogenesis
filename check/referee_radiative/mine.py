"""Referee's independent implementation: RGE (in delta = M - M0*1, no precision loss), own 2x2 Takagi,
own 3-flavour resonant Boltzmann solver (PU eps_mix, same convention as ULYSSES 2RESmix: source for B/3-L_a)."""
import sys, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from a5_cases import cases
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix
from scipy.integrate import solve_ivp, quad
from scipy.special import kn, kve
def r12(x): return kve(1,x)/kve(2,x)
allc=dict(cases); allc.update(cases_extra); order=['I','II','III','IV','V','VI','VII','VIII','IX']
LAM=2e16; K16=16*np.pi**2; v=174.0

def h0_of(k,M0):
    c=allc[k]; sc,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,M0,M0); return np.column_stack([ca,cs])

def rge_simple(h0,M0,model,tanb,lam=LAM,yt=None,hinit_is_low=False):
    """analytic leading order. returns h(M0), delta (2x2, M = M0*1 + delta)."""
    cM,C=(1.0,-1.5) if model=='SM' else (2.0,1.0)
    if yt is None: yt=0.0100*(1.0 if model=='SM' else np.sqrt(1+tanb**2))
    a=C*yt**2/K16; tL,t0=np.log(lam),np.log(M0)
    if hinit_is_low:   # h(M0)=h0 exactly; h(t)=diag(1,1,exp(a(t-t0)))h0
        g=lambda t: np.exp(a*(t-t0))
    else:              # h(Lam)=h0
        g=lambda t: np.exp(a*(t-tL))
    # int_{t0}^{tL} g^2 dt analytic
    if a==0: I2=tL-t0
    else: I2=(g(tL)**2-g(t0)**2)/(2*a)
    D0=np.diag([1,1,g(t0)]); hM=D0@h0
    He=np.conj(h0[:2].T)@h0[:2]; Ht=np.outer(np.conj(h0[2]),h0[2])
    Iint=2*np.real(He*(tL-t0)+Ht*I2)
    delta=-cM*M0*Iint/K16
    return hM,delta

def takagi2(delta,M0):
    """M = M0*1 + delta, delta real symmetric (checked). Returns masses ascending and V with V^T M V = diag."""
    assert np.allclose(np.imag(delta),0)
    d=np.real(delta)
    a,b,c=d[0,0],d[0,1],d[1,1]
    th=0.5*np.arctan2(2*b,a-c)
    R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    ev=np.diag(R.T@d@R)
    i=np.argsort(ev); R=R[:,i]; ev=ev[i]
    return M0+ev, ev, R   # masses, mass offsets (exact), V (real orthogonal)

def eps_pu(h,Mi_,Mj_,dM):
    """returns eps[i,a] (ULYSSES sign convention) for i=0,1; dM = M2-M1 exact."""
    A=np.conj(h.T)@h
    out=np.zeros((2,3))
    for i,j in [(0,1),(1,0)]:
        Mi=[Mi_,Mj_][i]; Mj=[Mi_,Mj_][j]
        Gj=A[j,j].real*Mj/(8*np.pi)
        dm2=(Mi-Mj)*(Mi+Mj)
        dm2=((-dM) if i==0 else dM)*(Mi+Mj)
        f=dm2*Mi*Gj/(dm2**2+Mi**2*Gj**2)
        for a in range(3):
            s=np.imag(np.conj(h[a,i])*h[a,j]*A[i,j])+(Mi/Mj)*np.imag(np.conj(h[a,i])*h[a,j]*A[j,i])
            out[i,a]=-s/(A[0,0].real*A[1,1].real)*f
    return out

mstar=1.0e-12  # GeV, as in ULYSSES default (referee value 1.07e-12 changes K by 7%)
def solve(h,M1,M2,dM,zmax=1000.,flav=True,ret_parts=False,Kscale=1.0):
    A=np.conj(h.T)@h
    K=np.array([A[i,i].real*v**2/[M1,M2][i]/mstar for i in range(2)])*Kscale
    P=np.array([[abs(h[a,i])**2/A[i,i].real for a in range(3)] for i in range(2)])
    eps=eps_pu(h,M1,M2,dM); r=M2/M1
    def neq(x): return 3/8*x**2*kn(2,x)
    def rhs(lz,y):
        z=np.exp(lz); zz=[z,r*z]
        N=y[:2]; Na=y[2:]
        # note: D2 = K2 z r^2 K1(rz)/K2(rz)/r? use ULYSSES form: k z a b/c with a=r^2 -> we mirror: D_i = K_i * z_i * K1/K2 * (M_i/M1)
        Dd=[K[0]*z*r12(z), K[1]*z*r**2*r12(r*z)]
        W=[K[0]/4*z**3*kn(1,z), K[1]*r/4*(r*z)**3*kn(1,r*z)]
        ne=[neq(z),neq(r*z)]
        dN=[-Dd[i]*(N[i]-ne[i]) for i in range(2)]
        dNa=[sum(eps[i,a]*Dd[i]*(N[i]-ne[i]) - W[i]*P[i,a]*Na[a] for i in range(2)) for a in range(3)]
        return z*np.array(dN+dNa)
    y0=np.zeros(5)
    s=solve_ivp(rhs,[np.log(1e-3),np.log(zmax)],y0,method='LSODA',rtol=1e-9,atol=1e-14)
    Na=s.y[2:,-1]; eta=0.013*Na.sum()
    if ret_parts: return eta,0.013*Na,eps,K,P
    return eta
