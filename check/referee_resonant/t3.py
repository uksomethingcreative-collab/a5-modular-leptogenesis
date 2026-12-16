import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
import ulysses, numpy as np
from odeintw import odeintw
from scipy.integrate import solve_ivp
for k in ['I','II']:
  h,Ms=build_h(k,1e6,1e-8,'atm')
  p={'m':-30,'M1':np.log10(Ms[0]),'M2':np.log10(Ms[1]),'M3':18.5}
  H=np.zeros((3,3),complex); H[:,:2]=h
  for i in range(3):
    for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(H[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(H[i,j])
  for mod in ['2RESsp','2RESmix']:
    u=ulysses.selectModel(mod,which_param='manual'); u.setParams(p); e0=u.EtaB
    # rerun with ULYSSES's own RHS but tight tolerance
    ETA=[u.epsiloniaaRESmix(a,i,j) if mod=='2RESmix' else u.epsiloniaaRES(a,i,j) for (a,i,j) in [(2,1,0),(1,1,0),(0,1,0),(2,0,1),(1,0,1),(0,0,1)]]
    C=[u.c1a(2),u.c1a(1),u.c1a(0),u.c2a(2),u.c2a(1),u.c2a(0)]; K=[np.real(u.k1),np.real(u.k2)]
    y0=np.zeros(5,complex)
    ys=odeintw(u.RHS,y0,u.zs,args=(ETA,C,K),atol=1e-14,rtol=1e-10)
    print(k,mod,"default EtaB %.4e  tight-tol %.4e"%(e0,0.013*np.real(ys[-1,2:]).sum()), "flav(t,m,e) default",np.array2string(u.ys[-1,1:4]*0.013,precision=3))
