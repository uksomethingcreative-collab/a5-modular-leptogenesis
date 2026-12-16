from common import *
import susy_uls
from susy_uls import patch
def runfull(h,M1,M2,susy,tanb,model):
    sb=np.sin(np.arctan(tanb)) if susy else 1.0
    kw=dict(which_param='manual')
    if susy: kw.update(vev=174.0*sb, mstar=0.5*1e-12*(1.58/1.08)*sb**2, gstar=228.75, normfact=0.013*((8/23)/(28/79))*(106.75/228.75)*2)
    u=patch(ulysses.selectModel(model,**kw),susy); hh=h/sb
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(hh[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(hh[i,j])
    u.setParams(p); e=u.EtaB; fi=u.flavourindices()
    return e.real, u.normfact*u.ys[-1,fi], [u.epsilon1ab(a,a).real for a in (2,1,0)], u.k1.real
for k,x in [('II',0.3),('VIII',0.1),('VII',0.3),('III',2)]:
    h,Ma,Mb=build_h(k,x,1e11)
    for lab,s,tb,mod in [('SM 2F',False,0,'2BE2F'),('SM 3F',False,0,'2BE3F'),('tb5 2F',True,5,'2BE2F'),('tb30 3F',True,30,'2BE3F')]:
        e,fl,eps,K=runfull(h,Ma,Mb,s,tb,mod)
        print("%-4s x=%-4g %-8s eta=%+.2e  per-flavour(tau,[mu],[e] or tau,tau-perp)=%s  eps1(t,m,e)=%s K1=%.1f"%(k,x,lab,e,np.array2string(fl,precision=2),np.round(np.array(eps)*1e7,2),K))
