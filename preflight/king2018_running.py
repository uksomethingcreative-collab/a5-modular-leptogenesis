"""Pre-flight: one-loop RG running for the Littlest Seesaw benchmarks of King, Molina Sedgwick & Rowley
(arXiv:1808.01005), reproducing what they did with REAP, and sizing the effect of running on leptogenesis.

Model: SM + 2 right-handed neutrinos, defined at Lambda_GUT, run to M_Z with each heavy neutrino
integrated out at its own mass (effective theories matched at the thresholds), as in their Section 3.

Conventions (Antusch, Kersten, Lindner, Ratz, hep-ph/0203233, hep-ph/0305273; the equations REAP solves):
  t = ln(mu/GeV); every beta below is 16 pi^2 d/dt.
  Neutrino Yukawa in King's left-right form lam (3 x n, lepton x N): m_nu = -v^2 lam M^-1 lam^T, v = 174 GeV.
  Weinberg operator kappa (3x3): m_nu = -(v_246^2/4) kappa; matching at M_n: kappa += 2 lam_n lam_n^T / M_n.
  Charged-lepton Yukawa Ye (3x3, right x left); Yu, Yd: diagonal (t, c, b), CKM neglected.
  g1 in GUT normalisation. Higgs quartic: -L contains (lam_H/4)(H^+ H)^2.
Betas (one loop, SM), with T = Tr(3 Yu^+Yu + 3 Yd^+Yd + Ye^+Ye + Ynu^+Ynu):
  gauge: b = (41/10, -19/6, -7)
  lam (LR):  3/2 (lam lam^+ - (Ye^+Ye)^T) lam + (T - 9/20 g1^2 - 9/4 g2^2) lam
  Ye:        Ye [3/2 Ye^+Ye - 3/2 Ynu^+Ynu] + (T - 9/4 g1^2 - 9/4 g2^2) Ye     (Ynu^+Ynu = conj(lam) lam^T)
  Yu:        Yu [3/2 Yu^+Yu - 3/2 Yd^+Yd] + (T - 17/20 g1^2 - 9/4 g2^2 - 8 g3^2) Yu
  Yd:        Yd [3/2 Yd^+Yd - 3/2 Yu^+Yu] + (T - 1/4 g1^2 - 9/4 g2^2 - 8 g3^2) Yd
  M (N x N): (lam^T conj(lam)) M + M (lam^+ lam)
  kappa:     A^T kappa + kappa A + (2T - 3 g2^2 + lam_H) kappa,  A = -3/2 Ye^+Ye + 1/2 Ynu^+Ynu
  lam_H:     6 lH^2 - 3 lH (3 g2^2 + 3/5 g1^2) + 3 g2^4 + 3/2 (3/5 g1^2 + g2^2)^2 + 4 lH T
             - 8 Tr[3 (Yu^+Yu)^2 + 3 (Yd^+Yd)^2 + (Ye^+Ye)^2 + (Ynu^+Ynu)^2]
These are cross-checked term by term against PyR@TE 3 (preflight/pyrate_check.py).
SM inputs at M_Z are run up without neutrinos, then iterated so that the full run reproduces them at M_Z."""
import sys, numpy as np, warnings
from scipy.integrate import solve_ivp
warnings.filterwarnings("ignore")
P16=16*np.pi**2; MZ=91.1876; V246=246.22
# SM inputs at M_Z (MS-bar)
aem,s2w,as_=1/127.95,0.23122,0.1180
e=np.sqrt(4*np.pi*aem); g2Z=e/np.sqrt(s2w); gpZ=e/np.sqrt(1-s2w); g1Z=np.sqrt(5/3)*gpZ; g3Z=np.sqrt(4*np.pi*as_)
SMZ=dict(g1=g1Z,g2=g2Z,g3=g3Z,yt=0.967,yc=0.00356,yb=0.0164,ye=0.000487/174.1,ymu=0.1027/174.1,ytau=1.7462/174.1,lH=0.52)

def pack(g,Yu,Yd,Ye,lH,lam,M,kap):
    return np.concatenate([np.array(g,float),Yu,Yd,[lH],Ye.ravel().view(float),lam.ravel().view(float),M.ravel().view(float),kap.ravel().view(float)])
def unpack(y,n):
    g=y[0:3]; Yu=y[3:5]; Yd=y[5:6]; lH=y[6]; i=7
    Ye=y[i:i+18].view(complex).reshape(3,3); i+=18
    lam=y[i:i+6*n].view(complex).reshape(3,n); i+=6*n
    M=y[i:i+2*n*n].view(complex).reshape(n,n); i+=2*n*n
    kap=y[i:i+18].view(complex).reshape(3,3)
    return g,Yu,Yd,Ye,lH,lam,M,kap
def rhs(t,y,n):
    g,Yu,Yd,Ye,lH,lam,M,kap=unpack(y.copy(),n)
    g1,g2,g3=g
    yu2=Yu**2; yd2=Yd**2
    E=Ye.conj().T@Ye                 # Ye^+ Ye  (lepton-doublet space)
    N=lam.conj()@lam.T if n else np.zeros((3,3),complex)   # Ynu^+ Ynu
    T=3*yu2.sum()+3*yd2.sum()+np.trace(E).real+np.trace(N).real
    dg=np.array([41/10*g1**3,-19/6*g2**3,-7*g3**3])
    # top/charm and bottom: diagonal; Yu^+Yd mixing neglected (only y_t, y_b matter)
    dYu=Yu*(1.5*yu2-1.5*np.array([yd2[0],0.0])+T-17/20*g1**2-9/4*g2**2-8*g3**2)
    dYd=Yd*(1.5*yd2-1.5*yu2[0]+T-1/4*g1**2-9/4*g2**2-8*g3**2)
    dYe=Ye@(1.5*E-1.5*N)+(T-9/4*g1**2-9/4*g2**2)*Ye
    dlH=(6*lH**2-3*lH*(3*g2**2+0.6*g1**2)+3*g2**4+1.5*(0.6*g1**2+g2**2)**2+4*lH*T
         -8*(3*(yu2**2).sum()+3*(yd2**2).sum()+np.trace(E@E).real+np.trace(N@N).real))
    if n:
        dlam=1.5*(lam@lam.conj().T-E.T)@lam+(T-9/20*g1**2-9/4*g2**2)*lam
        Q=lam.T@lam.conj(); dM=Q@M+M@Q.T
    else:
        dlam=np.zeros((3,0),complex); dM=np.zeros((0,0),complex)
    A=-1.5*E+0.5*N
    dk=A.T@kap+kap@A+(2*T-3*g2**2+lH)*kap
    return pack(dg/P16,dYu/P16,dYd/P16,dYe/P16,dlH/P16,dlam/P16,dM/P16,dk/P16)

def takagi(Ms):
    """Ms = U diag(d) U^T, d >= 0 ascending, U unitary."""
    u,s,vh=np.linalg.svd(Ms)
    # for symmetric Ms: Ms = u s vh, and vh^T = u * phase; build U from u with phase fix
    U=u.copy()
    ph=np.diag(U.conj().T@Ms@U.conj())
    U=U@np.diag(np.exp(0.5j*np.angle(ph)))
    d=np.real(np.diag(U.conj().T@Ms@U.conj()))
    o=np.argsort(d); return d[o],U[:,o]

def evolve(state,n,t0,t1):
    s=solve_ivp(rhs,(t0,t1),state,args=(n,),method='DOP853',rtol=1e-10,atol=1e-14)
    return s.y[:,-1]

def run_down(lam,Mdiag,Lgut,sm_gut,stop_at=None):
    """Run from Lambda_GUT to M_Z. lam: 3x2 (King's LR Yukawa, columns = M1 (lighter), M2).
    Returns low-scale quantities, and the Yukawas/masses just above M2 (for leptogenesis as in their fn. 4)."""
    g,Yu,Yd,Ye,lH=sm_gut
    lam=lam.astype(complex); M=np.diag(Mdiag).astype(complex); kap=np.zeros((3,3),complex)
    n=2; t=np.log(Lgut); at_M2=None
    while n>0:
        d,U=takagi(M); Mh=d[-1]
        y=evolve(pack(g,Yu,Yd,Ye,lH,lam,M,kap),n,t,np.log(Mh)); t=np.log(Mh)
        g,Yu,Yd,Ye,lH,lam,M,kap=unpack(y,n)
        d,U=takagi(M); lamU=lam@U.conj()          # mass basis: lam M^-1 lam^T = lamU diag(1/d) lamU^T
        if n==2: at_M2=(lamU.copy(),d.copy(),Ye.copy(),t)
        kap=kap+2*np.outer(lamU[:,-1],lamU[:,-1])/d[-1]
        lam=lamU[:,:-1]; M=np.diag(d[:-1]).astype(complex); n-=1
    y=evolve(pack(g,Yu,Yd,Ye,lH,lam,M,kap),0,t,np.log(MZ))
    g,Yu,Yd,Ye,lH,_,_,kap=unpack(y,0)
    return dict(g=g,Yu=Yu,Yd=Yd,Ye=Ye,lH=lH,kap=kap,at_M2=at_M2)

def sm_up(Lgut,start=SMZ):
    """SM-only run of the gauge and Yukawa couplings from M_Z to Lambda_GUT."""
    s=start
    Ye=np.diag([s['ye'],s['ymu'],s['ytau']]).astype(complex)
    y=evolve(pack([s['g1'],s['g2'],s['g3']],np.array([s['yt'],s['yc']]),np.array([s['yb']]),Ye,s['lH'],
                  np.zeros((3,0),complex),np.zeros((0,0),complex),np.zeros((3,3),complex)),0,np.log(MZ),np.log(Lgut))
    g,Yu,Yd,Ye,lH,_,_,_=unpack(y,0); return (g,Yu,Yd,Ye,lH)

def pmns_obs(kap,Ye):
    """Low-energy observables in King's conventions (their Eq. 10: U m U^T = diag, PMNS = U^+; PDG angles)."""
    m=-(V246**2/4)*kap
    w,Ue=np.linalg.eigh(Ye.conj().T@Ye)          # charged-lepton left rotation, ascending (e, mu, tau)
    mp=Ue.T@m@Ue
    d,U=takagi(mp)                                # mp = U diag U^T  -> PMNS = U
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2); s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    c12,c23=np.sqrt(1-s12**2),np.sqrt(1-s23**2)
    J=np.imag(U[0,0]*U[1,1]*U[0,1].conj()*U[1,0].conj())
    sd=J/(c12*s12*c23*s23*c13**2*s13)
    cd=(s12**2*s23**2+c12**2*c23**2*s13**2-abs(U[2,0])**2)/(2*s12*s23*c12*c23*s13)
    delta=np.degrees(np.arctan2(sd,cd))
    return dict(t12=np.degrees(np.arcsin(s12)),t13=np.degrees(np.arcsin(s13)),t23=np.degrees(np.arcsin(s23)),
                delta=delta,dm21=(d[1]**2-d[0]**2)*1e18,dm31=(d[2]**2-d[0]**2)*1e18,m=d*1e9)

# ---- their leptogenesis recipe, Eqs. 17-32, exactly as printed ----
def g_SM(x): return np.sqrt(x)*(1/(1-x)+1-(1+x)*np.log1p(1/x))
def recipe_YB(lam,M1,M2,v=246/np.sqrt(2),mstar=1.08e-3*1e-9,gstar=106.75):
    hh=lam.conj().T@lam
    eps=np.array([np.imag(lam[a,0].conj()*hh[0,1]*lam[a,1])/(8*np.pi*hh[0,0].real)*g_SM((M2/M1)**2) for a in range(3)])
    K=np.abs(lam[:,0])**2*v**2/(mstar*M1); P=np.abs(lam[:,0])**2/hh[0,0].real
    def eff(K,P):
        Nn=3*np.pi*K/4; Nb=Nn/(1+np.sqrt(Nn))**2
        zB=2+4*K**0.13*np.exp(-2.5/K)
        em=-(2/P)*np.exp(-3*np.pi*K/8)*(np.exp(P/2*Nb)-1)
        ep=2/(zB*K)*(1-np.exp(-K*zB*Nb/2))
        return em+ep
    Yeq=45/(np.pi**4*gstar)
    YD=Yeq*(eff(K[2],P[2])*eps[2]+eff(K[0]+K[1],P[0]+P[1])*(eps[0]+eps[1]))
    return -12/37*YD, eps, K

w=np.exp(1j*np.pi/3)
CASES={'A1':(lambda a,b: np.array([[0,b*w],[a,3*b*w],[a,b*w]]),0.00817,0.215,(5.10e10,3.28e14),1.0e16),
       'D1':(lambda a,b: np.array([[b/w,0],[b/w,a],[3*b/w,a]]),0.0456,0.00117,(1.08e10,1.59e12),1.0e16),
       'A2':(lambda a,b: np.array([[0,b*w],[a,3*b*w],[a,b*w]]),0.00806,0.0830,(5.05e10,5.07e13),2.0e16),
       'D2':(lambda a,b: np.array([[b/w,0],[b/w,a],[3*b/w,a]]),0.135,0.00116,(1.06e10,1.36e13),2.0e16)}
TABLE3={'A1':(34.20,8.58,45.33,7.43,2.49,-89.0,0.860),'D1':(34.32,8.64,44.24,7.33,2.48,-93.2,0.860),
        'A2':(34.30,8.59,45.62,7.36,2.50,-87.4,0.860),'D2':(34.33,8.59,44.24,7.34,2.50,-93.0,0.861)}

def tree_obs(lam,Ms):
    m=-(174.1**2)*lam@np.diag(1/np.array(Ms))@lam.T
    return pmns_obs(-4*m/V246**2,np.diag([1e-6,1e-4,1e-2]).astype(complex))

# SM inputs that reproduce their Table 3 (fitted below: 2 numbers against 24): Higgs quartic 0.902
# (m_h ~ 165 GeV) and y_t(M_Z) = 1.010, heavier than measured today; most likely the SM defaults of the
# REAP version they used. Run with --measured to use today's values (lam_H 0.52, y_t 0.967) instead.
REAP_LIKE=dict(lH=0.902,yt=1.010)
if __name__=="__main__":
    smz=SMZ.copy()
    if '--measured' not in sys.argv: smz.update(REAP_LIKE)
    print("SM inputs at M_Z:",'measured' if '--measured' in sys.argv else 'fitted to their Table 3',{q:round(smz[q],4) for q in ('lH','yt')})
    for k,(L,a,b,Ms,Lg) in CASES.items():
        lam=L(a,b); SMZ_=smz
        # SM couplings at Lambda_GUT, iterated so the full run lands on the M_Z inputs
        target=SMZ_.copy(); sm=sm_up(Lg,target)
        for it in range(3):
            r=run_down(lam,Ms,Lg,sm)
            g,Yu,Yd,Ye,lH=sm
            ye_low=np.sqrt(np.linalg.eigvalsh(r['Ye'].conj().T@r['Ye']))
            corr=dict(g1=SMZ_['g1']/r['g'][0],g2=SMZ_['g2']/r['g'][1],g3=SMZ_['g3']/r['g'][2],yt=SMZ_['yt']/r['Yu'][0],
                      yc=SMZ_['yc']/r['Yu'][1],yb=SMZ_['yb']/r['Yd'][0],ye=SMZ_['ye']/ye_low[0],ymu=SMZ_['ymu']/ye_low[1],
                      ytau=SMZ_['ytau']/ye_low[2],lH=SMZ_['lH']/r['lH'])
            target={q:target[q]*corr[q] for q in target}; sm=sm_up(Lg,target)
        r=run_down(lam,Ms,Lg,sm)
        o=pmns_obs(r['kap'],r['Ye']); t0=tree_obs(lam,Ms); T3=TABLE3[k]
        print(f"{k}: Lambda_GUT={Lg:.1e}  (tree level: t12 {t0['t12']:.2f} t13 {t0['t13']:.2f} t23 {t0['t23']:.2f} delta {t0['delta']:.1f})")
        print(f"    run to M_Z:  t12 {o['t12']:.2f} t13 {o['t13']:.2f} t23 {o['t23']:.2f} dm21 {o['dm21']*1e5:.2f}e-5 dm31 {o['dm31']*1e3:.3f}e-3 delta {o['delta']:.1f}")
        print(f"    King Table 3: t12 {T3[0]:.2f} t13 {T3[1]:.2f} t23 {T3[2]:.2f} dm21 {T3[3]:.2f}e-5 dm31 {T3[4]:.2f}e-3 delta {T3[5]:.1f}")
        lamU,d,_,tM2=r['at_M2']
        YB0,eps0,K0=recipe_YB(lam,*Ms); YB2,eps2,K2=recipe_YB(lamU,d[0],d[1])
        print(f"    their recipe Y_B (x1e-10): Yukawas at GUT {YB0*1e10:.3f} | run down to M2 (their fn. 4) {YB2*1e10:.3f}"
              f"  ratio {YB2/YB0:.3f} | published {T3[6]:.3f}")
