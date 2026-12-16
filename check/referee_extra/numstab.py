import numpy as np, warnings, sys; warnings.filterwarnings("ignore")
import drive, ulysses
from hcmp import my_h
from a5_cases_extra import cases_extra as cases
def run2(model,init,c,Mlight,x,**kw):
    Ma = Mlight if x>=1 else Mlight/x; Ms=x*Ma
    h=my_h(c,Ma,Ms); M=np.array([Ma,Ms]); o=np.argsort(M); h=h[:,o]; M=M[o]
    p={'m':-30,'M1':np.log10(M[0]),'M2':np.log10(M[1]),'M3':18.5}; H=np.zeros((3,3),complex); H[:,:2]=h
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(H[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(H[i,j])
    u=ulysses.selectModel(model,which_param='manual',initial_abundance=init,**kw); u.setParams(p); return float(np.real(u.EtaB))
for k,x,M in [('V',0.1,5.6e10),('VI',1/3,1.1e11),('I',10,5.6e11),('IV',10,5.6e11),('I',1.5,1e11),('I',10,3e12)]:
    for init in (0,1):
        print(k,x,"%.1e"%M,"init",init," default %.3e | zsteps 4000 %.3e | zmin 1e-4 %.3e"%(run2('2DME',init,cases[k],M,x),run2('2DME',init,cases[k],M,x,zsteps=4000),run2('2DME',init,cases[k],M,x,zmin=1e-4,zsteps=4000)),flush=True)
