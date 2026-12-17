"""Pati-Salam embedding tests for the two-RHN modular cases.
PS: (Q,L) in (4,2,1); (u^c,d^c,e^c,N^c) in (4bar,1,2). The same operator L F^c_i H gives the up-quark column i and the Dirac column i,
differing only by a discrete Clebsch f_i in {1 (from (1,2,2)), 3 (from (15,2,2))}; likewise down quark vs charged lepton.
Mapping A: N_atm <-> top family, N_sol <-> charm family, third (up) family RHN decoupled.
Mapping B (King-like): N_atm <-> up family, N_sol <-> charm, top-family RHN decoupled.
Outputs: eta_B for every discrete Clebsch choice; third-RHN decoupling bound; predicted |CKM| assuming V_dL = V_eL
(down and charged lepton from the same operators, so with the residual-symmetry eigenvector columns V_dL = U_l exactly)."""
import sys, os, numpy as np, warnings, itertools; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__))
for d in ('code','preflight','susy_dme','check/dme_check'): sys.path.insert(0,os.path.join(H,'..',d))
import king2018_running as KR, mssm_dme as S
from pts import allc, hM
from scipy.optimize import fsolve, minimize
OBS=6.12e-10; V=174.0
g,Yu,Yd,Ye,lH=KR.sm_up(2e16); yt,yc=Yu[0],Yu[1]; yu=2.87e-6*(yc/1.45e-3)   # y_u from 2510.01312 scaled to our y_c (ratio RG-invariant)
CKM=np.array([[0.97435,0.22500,0.00369],[0.22486,0.97349,0.04182],[0.00857,0.04110,0.99912]])  # PDG 2024 magnitudes
def cols(K):
    c=allc[K]; h,m1,m2=hM(K,0.5,1e11)          # directions only (atm column = the one with M_atm); x=0.5 -> M_sol lighter: col0=sol, col1=atm
    sol=h[:,0]/np.linalg.norm(h[:,0]); atm=h[:,1]/np.linalg.norm(h[:,1]); return c,atm,sol
def rawnorm(K):   # the model's m_a, m_s are defined with the raw vectors Y_atm, Y_sol (first entry 1), not unit vectors
    c=allc[K]; return np.linalg.norm(np.array(c['Ya'],complex)),np.linalg.norm(np.array(c['Ys'],complex))
def up_weights(atm,sol,big_on_atm,sv):
    sv=np.sort(sv)
    def F(l):
        G=np.column_stack([np.exp(l[0])*atm,np.exp(l[1])*sol]); return np.log(np.sort(np.linalg.svd(G,compute_uv=False)))-np.log(sv)
    l0=[np.log(sv[1]),np.log(sv[0])] if big_on_atm else [np.log(sv[0]),np.log(sv[1])]
    l,info,ier,msg=fsolve(F,l0,full_output=True)
    assert ier==1 and np.max(np.abs(F(l)))<1e-8
    return np.exp(l[0]),np.exp(l[1])
def eta(K,wa,ws,fa,fs):
    c=allc[K]; ma=c['ma']*1e-12; ms=c['r']*ma
    na,ns=rawnorm(K); ya,ys=fa*wa/na,fs*ws/ns; Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms
    h,m1,m2=hM(K,Ms/Ma,min(Ma,Ms)); zmin=min(1e-3,1e-2*m1/m2)
    return S.solve(h,[m1,m2],0,susy=False,zmin=zmin)/OBS, Ma, Ms
def ckm_from(top,charm):     # V_uL columns (u,c,t) in charged-lepton mass basis (rows e,mu,tau); CKM = V_uL^dagger V_dL, V_dL = 1
    t=top/np.linalg.norm(top); cc=charm-t*np.vdot(t,charm); cc/=np.linalg.norm(cc); u=np.cross(t.conj(),cc.conj()); u/=np.linalg.norm(u)
    Vu=np.column_stack([u,cc,t]); return np.abs(Vu.conj().T)
def show(M,label):
    print("   %s |V_us| %.3f |V_cb| %.3f |V_ub| %.3f |V_tb| %.3f   (observed 0.225, 0.042, 0.0037, 0.999)"%(label,M[0,1],M[1,2],M[0,2],M[2,2]))
if __name__=="__main__":
    print("GUT-scale (2e16, SM) y_t %.4f y_c %.3e y_u %.2e"%(yt,yc,yu))
    for K in sys.argv[1:] or ['VIII','V','VI','VII']:
        c,atm,sol=cols(K); print("\n=== case",K)
        # Mapping A
        wa,ws=up_weights(atm,sol,True,[yc,yt])
        print(" Mapping A (atm<->t, sol<->c): up-matrix column weights y_atm %.3f y_sol %.2e"%(wa,ws))
        for fa,fs in itertools.product((1,3),(1,3)):
            r,Ma,Ms=eta(K,wa,ws,fa,fs); print("   f_t=%d f_c=%d : M_atm %.1e M_sol %.1e  eta_B/obs %+.2f"%(fa,fs,Ma,Ms,r),flush=True)
        for f in (1,3): print("   third (u-family) RHN harmless (contamination <0.1 meV) if M_3 > %.1e GeV (f_u=%d)"%((f*yu*V)**2/1e-13,f))
        show(ckm_from(wa*atm,ws*sol),"predicted CKM, A:")
        # Mapping B
        wa,ws=up_weights(atm,sol,False,[yu,yc])
        print(" Mapping B (atm<->u, sol<->c, top RHN decoupled): weights y_atm %.2e y_sol %.2e"%(wa,ws))
        for fa,fs in itertools.product((1,3),(1,3)):
            try: r,Ma,Ms=eta(K,wa,ws,fa,fs); print("   f_u=%d f_c=%d : M_atm %.1e M_sol %.1e  eta_B/obs %+.3f"%(fa,fs,Ma,Ms,r),flush=True)
            except Exception as e: print("   f_u=%d f_c=%d : solver failed (%s)"%(fa,fs,e))
        for f in (1,3): print("   top-family RHN harmless only if M_3 > %.1e GeV (f_t=%d)"%((f*yt*V)**2/1e-13,f))
        # best possible top direction (free), charm from sol column
        def chi(p):
            t=np.array([p[0]+1j*p[1],p[2]+1j*p[3],p[4]+1j*p[5]]); M=ckm_from(t*yt+0j,ws*sol+wa*0)
            return sum(((M[i,j]-CKM[i,j])/(0.1*CKM[i,j]+1e-3))**2 for i in range(3) for j in range(3))
        best=min((minimize(chi,np.random.default_rng(s).normal(size=6),method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-8,fatol=1e-10)) for s in range(12)),key=lambda r:r.fun)
        t=best.x[0::2]+1j*best.x[1::2]; t/=np.linalg.norm(t)
        show(ckm_from(t,ws*sol),"predicted CKM, B (best free top direction, |t|=%s):"%np.round(np.abs(t),3))
