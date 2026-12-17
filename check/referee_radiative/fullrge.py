"""Full one-loop running: gauge + 3rd-generation Yukawas (coupled y_tau), flavour-blind and h h^dag h terms in dh/dt,
delta = M - M0*1 integrated directly. Model SM or MSSM (MSSM above 1 TeV, SM below)."""
import numpy as np
from scipy.integrate import solve_ivp
K16=16*np.pi**2
MT=173.0
def sm_rhs(t,y):
    g1,g2,g3,yt,yb,ytau=y
    T=3*yt**2+3*yb**2+ytau**2
    return np.array([41/10*g1**3,-19/6*g2**3,-7*g3**3,
        yt*(1.5*yt**2-1.5*yb**2+T-17/20*g1**2-9/4*g2**2-8*g3**2),
        yb*(1.5*yb**2-1.5*yt**2+T-1/4*g1**2-9/4*g2**2-8*g3**2),
        ytau*(1.5*ytau**2+T-9/4*g1**2-9/4*g2**2)])/K16
def mssm_rhs(t,y):
    g1,g2,g3,yt,yb,ytau=y
    return np.array([33/5*g1**3,1*g2**3,-3*g3**3,
        yt*(6*yt**2+yb**2-13/15*g1**2-3*g2**2-16/3*g3**2),
        yb*(6*yb**2+yt**2+ytau**2-7/15*g1**2-3*g2**2-16/3*g3**2),
        ytau*(4*ytau**2+3*yb**2-9/5*g1**2-3*g2**2)])/K16
# MSbar at m_t (approx): g1 GUT-normalised
y_mt=np.array([0.462,0.648,1.164,0.94,0.0157,0.0102])
def gauge_yuk_at(mu,model,tanb,MS=1e3):
    """returns function t->(couplings) on [ln mu_low, ln mu_high] via dense interpolation, from m_t up to 3e19"""
    s=solve_ivp(sm_rhs,[np.log(MT),np.log(MS)],y_mt,rtol=1e-10,atol=1e-12)
    y=s.y[:,-1].copy()
    if model=='SM':
        s2=solve_ivp(sm_rhs,[np.log(MS),np.log(3e19)],y,rtol=1e-10,atol=1e-12,dense_output=True)
    else:
        sb=np.sin(np.arctan(tanb)); cb=np.cos(np.arctan(tanb))
        y[3]/=sb; y[4]/=cb; y[5]/=cb
        s2=solve_ivp(mssm_rhs,[np.log(MS),np.log(3e19)],y,rtol=1e-10,atol=1e-12,dense_output=True)
    return s2.sol

def run_full(hL,M0,model,tanb,lam=2e16,hhh=True,blind=True,coupled=True,ytconst=None):
    sol=gauge_yuk_at(None,model,tanb)
    cM=1.0 if model=='SM' else 2.0
    sc=abs(hL).max(); ds=1e-9
    def f(t,Y):
        h=(Y[:6]+1j*Y[6:12]).reshape(3,2)*sc
        dl=(Y[12:16]).reshape(2,2)*ds*M0
        g1,g2,g3,yt,yb,ytau=sol(t)
        if not coupled: ytau=ytconst
        A=np.conj(h.T)@h; P=np.diag([0,0,ytau**2])
        if model=='SM':
            fl=3*yt**2+3*yb**2+ytau**2+np.trace(A).real-9/20*g1**2-9/4*g2**2
            dh=-1.5*P@h+(1.5*h@np.conj(h.T)@h if hhh else 0)+(fl*h if blind else 0)
        else:
            fl=3*yt**2+np.trace(A).real-3/5*g1**2-3*g2**2
            dh=P@h+(3*h@np.conj(h.T)@h if hhh else 0)+(fl*h if blind else 0)
        M=M0*np.eye(2)+dl
        dM=cM*(A.conj()@M+M@A)
        pass  # Im part = [M,ImA]/... is O(delta*|h|^2), second order; dropped
        dh=dh/K16/sc; dM=dM.real/K16/(ds*M0)
        return np.concatenate([dh.real.ravel(),dh.imag.ravel(),dM.ravel()])
    Y0=np.concatenate([(hL/sc).real.ravel(),(hL/sc).imag.ravel(),np.zeros(4)])
    s=solve_ivp(f,[np.log(lam),np.log(M0)],Y0,rtol=1e-11,atol=1e-13,method='DOP853')
    Y=s.y[:,-1]
    return (Y[:6]+1j*Y[6:12]).reshape(3,2)*sc, Y[12:16].reshape(2,2)*ds*M0
