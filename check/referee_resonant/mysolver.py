"""Independent referee solver: two near-degenerate N, 3 flavours, decays + inverse decays only.
eps from Pilaftsis-Underwood (hep-ph/0506107 eq. for eps_{l,i}), physical lepton asymmetry convention,
L = -h_{l i} Lbar_l Phi~ N_i, m_nu = -v^2 h M^-1 h^T.  Tracks Delta_a = B/3 - L_a, so source = -eps_phys."""
import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
import numpy as np, warnings; warnings.filterwarnings("ignore")
from scipy.integrate import solve_ivp
from scipy.special import kn, kv, kve
from a5_resonant import allc, basis, h_matrix
v=174.0; MP=1.22e19; gs=106.75
mstar=16*np.pi**2.5*np.sqrt(gs)/(3*np.sqrt(5))*v**2/MP   # GeV
def build_h(k,M,d,lighter):
    c=allc[k]; sc,perm,conj,B,_=basis(c)
    Ma,Ms=(M,M*(1+d)) if lighter=='atm' else (M*(1+d),M)
    ca,cs=h_matrix(c,B,conj,Ma,Ms); cols=(ca,cs) if lighter=='atm' else (cs,ca)
    return np.array(cols).T, np.array([M,M*(1+d)])     # h[alpha,i], i=0 lighter
def eps_PU(h,Ms,osc=False):
    hh=h.conj().T@h; G=np.real(np.diag(hh))*Ms/(8*np.pi)
    e=np.zeros((2,3))
    for i in range(2):
        j=1-i; Mi,Mj=Ms[i],Ms[j]
        num=np.imag(h[:,i].conj()*h[:,j]*hh[i,j]+(Mi/Mj)*h[:,i].conj()*h[:,j]*hh[j,i])/np.real(hh[i,i]*hh[j,j])
        # (Mi^2-Mj^2) computed as (Mi-Mj)(Mi+Mj) to avoid cancellation at tiny d
        dm2=(Mi-Mj)*(Mi+Mj)
        f=dm2*Mi*G[j]/(dm2**2+Mi**2*G[j]**2)
        if osc:
            det=np.linalg.det(np.real(hh))/np.real(hh[0,0]*hh[1,1])
            f+=dm2*Mi*G[j]/(dm2**2+det*(Mi*G[i]+Mj*G[j])**2)
        e[i]=num*f
    return e, G/Ms
# Nardi-Nir-Roulet-Racker (hep-ph/0601084) all-Yukawa-in-equilibrium spectator factors, normalised as 2*A^l and 2*C^H
Cl=np.full((3,3),-32/711.); np.fill_diagonal(Cl,442/711.); CH=np.full(3,16/79.)
def solve(h,Ms,spect=False,zmax=1000.,thermal=False,osc=False,eps=None,ret_flav=False):
    e,_=eps_PU(h,Ms,osc) if eps is None else (eps,None)
    hh=h.conj().T@h; mt=np.real(np.diag(hh))*v**2/Ms; K=mt/mstar
    P=(np.abs(h)**2/np.real(np.diag(hh))).T   # P[i,alpha]
    r=Ms/Ms[0]
    Amat=Cl+CH[None,:] if spect else np.eye(3)
    def neq(x): return 3/8*x**2*kv(2,x)
    def rhs(z,y):
        N=y[:2]; D=y[2:]
        out=np.zeros(5)
        for i in range(2):
            x=r[i]*z
            Di=K[i]*r[i]**2*z*kve(1,x)/kve(2,x)
            Wi=0.25*K[i]*r[i]*x**3*kv(1,x)
            Ne=neq(x)
            out[i]=-Di*(N[i]-Ne)
            # Delta_a = B/3-L_a : source -eps_phys, washout of L_a -> -W P (A.Delta)
            out[2:]+=-e[i]*Di*(N[i]-Ne) - Wi*P[i]*(Amat@D)
        return out
    y0=np.array([neq(1e-3*r[0]) if thermal else 0., neq(1e-3*r[1]) if thermal else 0.,0,0,0])
    s=solve_ivp(rhs,(1e-3,zmax),y0,method='LSODA',rtol=1e-8,atol=1e-16,dense_output=True)
    eta=0.01277*np.sum(s.y[2:,-1])  # a_sph(28/79)/f(27.74) ~ 0.0128 (ULYSSES uses 0.013)
    if ret_flav: return eta, 0.01277*s.y[2:,-1], s
    return eta
