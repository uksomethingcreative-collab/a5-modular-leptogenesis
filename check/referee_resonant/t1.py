import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
import numpy as np, warnings; warnings.filterwarnings("ignore")
import ulysses
from a5_resonant import allc, order, basis, h_matrix
def mk(k,M,d,lighter):
    c=allc[k]; sc,perm,conj,B,_=basis(c)
    Ma,Ms=(M,M*(1+d)) if lighter=='atm' else (M*(1+d),M)
    ca,cs=h_matrix(c,B,conj,Ma,Ms); cols=(ca,cs) if lighter=='atm' else (cs,ca)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    p={'m':-30,'M1':np.log10(M),'M2':np.log10(M*(1+d)),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u=ulysses.selectModel('2RESmix',which_param='manual'); u.setParams(p); return u,h
for k in ['I','II','IX']:
  for d in [1e-1,1e-2,1e-3]:
    u,h=mk(k,1e6,d,'atm')
    assert np.allclose(u.h,h)
    res=[np.real(u.epsiloniaaRESmix(a,0,1)) for a in range(3)]
    res2=[np.real(u.epsiloniaaRES(a,0,1)) for a in range(3)]
    hier=[np.real(u.epsilon1ab(a,a)) for a in range(3)]
    reg=[np.real(u.epsilon1ab_reg(a,a)) for a in range(3)]
    print(k,d,"RESmix",np.array2string(np.array(res),precision=3),"RES",np.array2string(np.array(res2),precision=3),"\n      hier",np.array2string(np.array(hier),precision=3),"reg",np.array2string(np.array(reg),precision=3))
