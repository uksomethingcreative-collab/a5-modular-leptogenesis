from common import *
from susy_uls import fC,fS,f1_mssm,_eps_ab,patch
# 1. loop functions vs ULYSSES and literature closed forms
u=ulysses.selectModel('2BE2F',which_param='manual')
for r in [1.2,1.5,2,3,10,30,100]:
    y=r*r
    print("r=%6g  ULYSSES f1=%.6f  -(2/3)r fC=%.6f   fS/fC=%.4f   MSSM f1=%.5f"%(r,u.f1(r),-(2/3)*r*fC(y),fS(y)/fC(y),f1_mssm(None,r)))
# 2. independent Covi-style flavoured eps (SM and MSSM) vs ULYSSES / patch
def covi(h,M,i,a,mssm):
    hh=h.conj().T@h; out=0
    for j in range(3):
        if j==i: continue
        y=(M[j]/M[i])**2
        g=fS(y) if mssm else fC(y); s=(2. if mssm else 1.)/(1-y)
        out+=np.imag(np.conj(h[a,i])*h[a,j]*hh[i,j])*g+np.imag(np.conj(h[a,i])*h[a,j]*hh[j,i])*s
    return out/(8*np.pi*hh[i,i].real)
from common import build_h
h,M1,M2=build_h('II',0.3,1e11)
def mk(susy):
    uu=ulysses.selectModel('2BE2F',which_param='manual')
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    uu.setParams(p); return patch(uu,susy)
us,um=mk(False),mk(True)
M=[M1,M2,10**18.5]
for a in range(3):
    print("a=%d SM: ULY %.4e covi %.4e | MSSM: patch %.4e covi %.4e | ratio patch/ULY %.3f"%(a,us.epsilon1ab(a,a).real,covi(h,M,0,a,False),um.epsilon1ab(a,a).real,covi(h,M,0,a,True),um.epsilon1ab(a,a).real/us.epsilon1ab(a,a).real))
    print("     eps2: SM %.4e covi %.4e | MSSM %.4e covi %.4e"%(us.epsilon2ab(a,a).real,covi(h,M,1,a,False),um.epsilon2ab(a,a).real,covi(h,M,1,a,True)))
print("sum_a eps1 SM",sum(us.epsilon1ab(a,a).real for a in range(3)),"MSSM",sum(um.epsilon1ab(a,a).real for a in range(3)))
# 3. are the patched methods really used inside EtaB? count calls
for model in ['2BE2F','2BE3F']:
    cnt={'f1':0,'e1':0,'e2':0}
    uu=ulysses.selectModel(model,which_param='manual')
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    uu.setParams(p); patch(uu,True)
    o1,o2,of=uu.epsilon1ab,uu.epsilon2ab,uu.f1
    import types
    def w(fn,key):
        def g(*a): cnt[key]+=1; return fn(*a)
        return g
    uu.epsilon1ab=w(o1,'e1'); uu.epsilon2ab=w(o2,'e2'); uu.f1=w(of,'f1')
    e=uu.EtaB; print(model,"EtaB",e,"calls",cnt)
    # epsilon (unpatched) is called too but result discarded: check
    import inspect; src=inspect.getsource(type(uu).EtaB.fget); print("  uses self.epsilon( (discarded first _ETA):", "self.epsilon(" in src)
