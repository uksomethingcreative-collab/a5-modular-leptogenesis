"""Validation of the approximate MSSM leptogenesis patch:
 1) MSSM/SM loop-function ratio -> 2 in the hierarchical limit;
 2) with SM settings the patched CP asymmetry code reproduces ULYSSES exactly;
 3) hierarchical CSD(3) benchmark: eta_MSSM/eta_SM ~ 1.25 (literature estimate ~sqrt(2) in strong washout)."""
import numpy as np, sys, os, warnings, ulysses; warnings.filterwarnings("ignore")
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here); sys.path.insert(0,os.path.join(here,'..','code'))
from susy_uls import run, fC, fS, _eps_ab
from a5_cases import cases
from a5_lepto import basis, h_matrix
for y in [100,1e4]: print("loop ratio MSSM/SM at y=%g: %.3f"%(y,fS(y)/fC(y)))
c=cases['II']; sc,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,1e11,3e11)
h=np.zeros((3,3),complex); h[:,0]=ca; h[:,1]=cs
u=ulysses.selectModel('2BE2F',which_param='manual'); p={'m':-30,'M1':11,'M2':np.log10(3e11),'M3':18.5}
for i in range(3):
    for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
u.setParams(p)
print("SM-mode eps check (should be equal):",np.real(u.epsilon1ab(2,2)),np.real(_eps_ab(u,0,None,2,2,2/3)))
v=174.; eta=2*np.pi/3; ma,mb=0.0265,0.00268   # CSD(3) approx light-mass parameters (eV)
M1,M2=1e11,1e13
hb=np.zeros((3,3),complex); hb[:,0]=1j*np.sqrt(ma*1e-9*M1)/v*np.array([0,1,1]); hb[:,1]=1j*np.sqrt(mb*1e-9*M2)/v*np.exp(1j*eta/2)*np.array([1,3,1])
s,_=run(hb,M1,M2,susy=False,model='2BE2F'); m,_=run(hb,M1,M2,susy=True,tanb=5,model='2BE2F')
print("CSD(3) hierarchical benchmark: SM %.3e  MSSM(tanb=5) %.3e  ratio %.2f"%(s,m,m/s))
