"""Radiative resonant leptogenesis for the nine A5 cases (exploratory).
Assumption: the two heavy neutrinos are exactly degenerate, M_atm = M_sol = M0, at Lambda = 2e16 GeV (e.g. by a symmetry).
One-loop running from Lambda down to M0 (Antusch, Kersten, Lindner, Ratz, hep-ph/0203233; our h = Y_nu^T, rows e,mu,tau):
   16pi^2 dM/dt = c_M [ (h^+h)^* M + M (h^+h) ],         c_M = 1 (SM), 2 (MSSM)
   16pi^2 dh/dt = C y_tau^2 P_tau h  (+ flavour-blind terms, which only rescale h),  C = -3/2 (SM), +1 (MSSM)
   (h^+h-terms in dh/dt are O(|h|^2) <= 1e-9 and dropped.)
The running splits the masses (d ~ ln(Lambda/M)/pi x Gamma/M, independent of M) and, through y_tau, gives the CP phase.
At M0 we diagonalise M (Takagi), rotate h into the mass basis, and feed ULYSSES 2RESmix (reference; see note 4f).
Boundary value: h(Lambda) = low-scale h of each case built with M_atm = M_sol = M0 (light-neutrino fit kept to first order).
Which heavy neutrino ends up lighter is NOT chosen: the running decides it, so the sign of eta_B is a prediction."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code'))
import ulysses
from a5_cases import cases
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix
from scipy.integrate import solve_ivp
allc=dict(cases); allc.update(cases_extra); order=['I','II','III','IV','V','VI','VII','VIII','IX']
LAM=2e16; obs=6.1e-10
def run(h0,M0,model,tanb):
    """Leading-order solution. h(t) = diag(1,1,exp(C yt^2 (t-tL)/16pi^2)) h0 exactly (given the dropped terms);
    M stays M0*1 + delta, delta = -(cM M0/16pi^2) * int_{t0}^{tL} 2 Re[h^+h](t) dt  (first order in |h|^2, exact to 1e-25)."""
    cM,C=(1.0,-1.5) if model=='SM' else (2.0,1.0)
    yt=0.0100*(1.0 if model=='SM' else np.sqrt(1+tanb**2))
    tL,t0=np.log(LAM),np.log(M0)
    def hof(t):
        D=np.diag([1,1,np.exp(C*yt**2*(t-tL)/(16*np.pi**2))]); return D@h0
    ts=np.linspace(t0,tL,401); vals=np.array([2*np.real(np.conj(hof(t).T)@hof(t)) for t in ts])
    I=np.trapezoid(vals,ts,axis=0)
    delta=-cM*M0*I/(16*np.pi**2)          # M = M0*1 + delta; diagonalise delta directly (avoids round-off, referee fix)
    return hof(t0),delta
def takagi(M):
    # M complex symmetric 2x2 (here essentially real): M = W^* diag(m) W^dagger, with W unitary
    w,V=np.linalg.eigh(M.real) if np.allclose(M.imag,0,atol=1e-30*abs(M).max()) else (None,None)
    if w is None:
        u,s,vh=np.linalg.svd(M); w=s; V=u
    ph=np.exp(-0.5j*np.angle(np.diag(V.T@M@V)))
    V=V@np.diag(ph)
    return np.real(np.diag(V.T@M@V)),V
def eta_res(h,m1,m2):
    p={'m':-30,'M1':np.log10(m1),'M2':np.log10(m2),'M3':18.5}
    HH=np.zeros((3,3),complex); HH[:,:2]=h
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(HH[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(HH[i,j])
    u=ulysses.selectModel('2RESmix',which_param='manual'); u.setParams(p); return float(np.real(u.EtaB))
if __name__=="__main__":
    scen=[('SM',0),('MSSM',10),('MSSM',30),('MSSM',50)]
    for M0 in [1e4,1e6]:
        print("\n=== M0 = %.0e GeV (exact degeneracy at 2e16 GeV) ==="%M0)
        for k in order:
            c=allc[k]; sc,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,M0,M0)
            h0=np.column_stack([ca,cs])        # column 0 = 'atm', column 1 = 'sol'
            row=[]
            for model,tb in scen:
                h,dl=run(h0,M0,model,tb)
                w,V=np.linalg.eigh(dl); m=M0+w                 # delta is real symmetric; eigh sorts ascending
                hm=h@V                              # Yukawas in the mass basis
                d=(m[1]-m[0])/m[0]
                G=(np.conj(hm.T)@hm)[0,0].real/(8*np.pi)
                atm_frac=abs(V[0,0])**2            # weight of the original 'atm' state in the lighter neutrino
                e=eta_res(hm,m[0],m[1])
                row.append("%s%s: d/(G/M) %4.1f, lighter=%3.0f%% atm, eta %+.1e%s"%(model,("" if model=='SM' else str(tb)),d/G,100*atm_frac,e," OK" if e>=obs else ""))
            print("%-4s "%k+" | ".join(row),flush=True)
