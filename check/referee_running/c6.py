import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from c3 import eps_run
from common import *
def run(m,eps): J=np.diag([1,1,np.exp(-eps)]); return J@m@J
k=1/(16*np.pi**2)
def eps_const(tb,Lam): return (0.0100*np.sqrt(1+tb**2))**2*np.log(Lam/1e3)*k - 1.5*0.01**2*np.log(1e3/91.19)*k
tbs=np.arange(2,61,1.0); J0,sJ=0.3036,0.0064
E={}
for Lam in [1e11,2e16]:
    E[('c',Lam)]=np.array([eps_const(t,Lam) for t in tbs]); E[('r',Lam)]=np.array([eps_run(t,Lam)[0] for t in tbs])
def rng(ok):
    if ok.all(): return "any"
    if not ok.any(): return "none"
    a,b=tbs[ok].min(),tbs[ok].max()
    if a==2: return "<=%d"%b
    if b==60: return ">=%d"%a
    return "%d-%d"%(a,b)
for mode in ['c','r']:
    print("\nmode",{'c':'const y_tau (note)','r':'running y_tau (coupled 1-loop MSSM)'}[mode])
    for kk in order:
        mm,_,_=lowmat(kk); s0=myangles(mm)[0]; out=[]
        for Lam in [1e11,2e16]:
            s=np.array([myangles(run(mm,e))[0] for e in E[(mode,Lam)]])
            out+= [rng(np.abs(s-J0)<=n*sJ) for n in (1,2)]
        print("%-4s %.4f | 1e11: %s / %s | 2e16: %s / %s"%(kk,s0,*out))
