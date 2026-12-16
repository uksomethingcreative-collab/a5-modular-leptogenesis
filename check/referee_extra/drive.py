"""Independent ULYSSES driver: own Yukawa (paper P_l + A5 contraction + conjugation), own ordering, eps_ee fix verified."""
import numpy as np, warnings, sys, json, time
warnings.filterwarnings("ignore")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
import ulysses, ulysses.etab2BE2F as m2
import uls_fix
assert m2.fast_RHS is uls_fix.fixed_RHS, "eps_ee fix not active"
from hcmp import my_h
from a5_cases_extra import cases_extra as cases
def run(model,init,c,Mlight,x):
    Ma = Mlight if x>=1 else Mlight/x; Ms=x*Ma
    h=my_h(c,Ma,Ms); M=np.array([Ma,Ms])
    o=np.argsort(M); h=h[:,o]; M=M[o]
    p={'m':-30,'M1':np.log10(M[0]),'M2':np.log10(M[1]),'M3':18.5}
    H=np.zeros((3,3),complex); H[:,:2]=h
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(H[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(H[i,j])
    u=ulysses.selectModel(model,which_param='manual',initial_abundance=init); u.setParams(p); return float(np.real(u.EtaB))
setups=[('dme0','2DME',0),('dmeT','2DME',1),('be2f','2BE2F',0),('be1f','2BE1F',0)]
pts={'V':(1/10,[3e10,5.6e10,1e11,2e11]),'VI':(1/3,[3e10,5.9e10,1.1e11,2e11]),
     'I':(10,[1e11,3.2e11,5.6e11,1e12,1.8e12,3e12]),'IV':(10,[1e11,3.2e11,5.6e11,1e12,1.8e12,3e12])}
if __name__!="__main__": pts={}
out={}
for k,(x,Ms) in pts.items():
    for tag,model,init in setups:
        if tag=='be1f' and k in ('V','VI'): pass
        vals=[run(model,init,cases[k],M,x) for M in Ms]; out[(k,tag)]=vals
        print("%-3s x=%-5.3g %-5s "%(k,x,tag)+" ".join("%.1e:%+.2e"%(M,v) for M,v in zip(Ms,vals)),flush=True)
json.dump({"%s|%s"%kk:v for kk,v in out.items()},open('drive_out.json','w'))
