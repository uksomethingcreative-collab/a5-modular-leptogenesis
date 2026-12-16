from common import *
from susy_uls import patch
import types
def go(h,M1,M2,tanb,model,fD,fW):
    sb=np.sin(np.arctan(tanb))
    u=ulysses.selectModel(model,which_param='manual',vev=174*sb,mstar=1e-12*(1.58/1.08)*sb**2,normfact=0.013*((8/23)/(28/79))*(106.75/228.75)*2)
    patch(u,True)
    B=ulysses.ULSBase
    u.D1=types.MethodType(lambda s,k,z: B.D1(s,fD*k,z),u); u.D2=types.MethodType(lambda s,k,z: B.D2(s,fD*k,z),u)
    u.W1=types.MethodType(lambda s,k,z: B.W1(s,fW*k,z),u); u.W2=types.MethodType(lambda s,k,z: B.W2(s,fW*k,z),u)
    hh=h/sb; p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(hh[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(hh[i,j])
    u.setParams(p); return u.EtaB.real
v=174.; eta=2*np.pi/3; ma,mb=0.0265,0.00268
hb=np.zeros((3,3),complex); hb[:,0]=1j*np.sqrt(ma*1e-9*1e11)/v*np.array([0,1,1]); hb[:,1]=1j*np.sqrt(mb*1e-9*1e13)/v*np.exp(1j*eta/2)*np.array([1,3,1])
pts=[('CSD3 bench',hb,1e11,1e13,5,'2BE2F')]
for k,x,tb,mod in [('II',0.3,5,'2BE2F'),('II',0.3,30,'2BE3F'),('VIII',0.1,30,'2BE3F'),('VII',0.3,30,'2BE3F'),('III',2,5,'2BE2F')]:
    h,Ma,Mb=build_h(k,x,1e11); pts.append(('%s x=%g tb%d %s'%(k,x,tb,mod),h,Ma,Mb,tb,mod))
for lab,h,Ma,Mb,tb,mod in pts:
    r={(fD,fW):go(h,Ma,Mb,tb,mod,fD,fW) for fD,fW in [(2,2),(1,2),(2,4/3),(1,1),(2,4)]}
    base=r[(2,2)]
    print("%-24s code(D2K,W2K)=%+.3e | D=K,W=2K x%.2f | D=2K,W=4/3K x%.2f | D=K,W=K x%.2f | D=2K,W=4K x%.2f"%(lab,base,r[(1,2)]/base,r[(2,4/3)]/base,r[(1,1)]/base,r[(2,4)]/base))
