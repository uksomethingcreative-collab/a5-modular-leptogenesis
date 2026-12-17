"""Natural branch (top-like coupling on N_atm). Find the Clebsch-like factor f* at which eta_B = observed, and
cross-check that the solver's Yukawa matrix has singular values f*(y_c, y_t)."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
exec(open(os.path.join(H,'so10_test.py')).read().split("OBS=6.12e-10")[0])
OBS=6.12e-10
def run(f,mu,init):
    yt,yc=yuk(mu); big,ya,ys=[t for t in solve_y(f*np.array([yc,yt])) if t[0]=='atm'][0]
    Ma=ya**2*V**2/ma; Ms=ys**2*V**2/ms; h,m1,m2=hM('VIII',Ms/Ma,min(Ma,Ms))
    return S.solve(h,[m1,m2],init,susy=False),h,m1,m2,yt,yc
for mu in (2e16,1e12):
    for init in (0,1):
        fs=brentq(lambda f: run(f,mu,init)[0]-OBS,1.0,3.0,xtol=1e-3)
        e,h,m1,m2,yt,yc=run(fs,mu,init); sv=np.sort(np.linalg.svd(h[:,:2],compute_uv=False))
        print("mu %.0e %-8s f* = %.2f  -> M1 %.2e GeV (N_sol)  M2 %.2e GeV  | solver Yukawa singular values %.3e %.3f vs f*(y_c,y_t) %.3e %.3f"%(
            mu,'zero' if init==0 else 'thermal',fs,m1,m2,sv[0],sv[1],fs*yc,fs*yt),flush=True)
