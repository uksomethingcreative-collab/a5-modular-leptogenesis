"""Same SO(10)/up-quark sizing for all nine cases (mu = 2e16 GeV, natural branch = top-like coupling on N_atm,
plus the other branch), eta_B at zero start, f = 1, 2, 3. Asks: does the relation single out any cases?"""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
exec(open(os.path.join(H,'so10_test.py')).read().split("c=cases['VIII']")[0])
OBS=6.12e-10; V=174.0
def yuk(mu):
    g,Yu,Yd,Ye,lH=KR.sm_up(mu); return Yu[0],Yu[1]
yt,yc=yuk(2e16)
from pts import allc as cases
import sys as _s
KEYS=_s.argv[1:] or list(cases)
for K in KEYS:
    c=cases[K]; a=np.array(c['Ya'],complex); s=np.array(c['Ys'],complex); ma=c['ma']*1e-12; ms=c['r']*ma
    row=[]
    for f in (1.0,2.0,3.0):
        sv=f*np.array([yc,yt]); res={}
        for big in ('atm','sol'):
            from scipy.optimize import fsolve
            def F(l):
                G=np.column_stack([np.exp(l[0])*a,np.exp(l[1])*s]); return np.log(np.sort(np.linalg.svd(G,compute_uv=False)))-np.log(sv)
            l0=[np.log(sv[1]/np.linalg.norm(a)),np.log(sv[0]/np.linalg.norm(s))] if big=='atm' else [np.log(sv[0]/np.linalg.norm(a)),np.log(sv[1]/np.linalg.norm(s))]
            l,info,ier,msg=fsolve(F,l0,full_output=True)
            if ier!=1 or np.max(np.abs(F(l)))>1e-8: res[big]=None; continue
            Ma=np.exp(2*l[0])*V**2/ma; Ms=np.exp(2*l[1])*V**2/ms
            if min(Ma,Ms)>1e16: res[big]=None; continue
            h,m1,m2=hM(K,Ms/Ma,min(Ma,Ms)); res[big]=(S.solve(h,[m1,m2],0,susy=False)/OBS,min(Ma,Ms))
        row.append(res)
    def fmt(r): return "  ---   " if r is None else "%+6.2f@%.0e"%r
    print("%-4s"%K+"".join("  f=%g atm-heavy %s | sol-heavy %s"%(f,fmt(r['atm']),fmt(r['sol'])) for f,r in zip((1,2,3),row)),flush=True)
