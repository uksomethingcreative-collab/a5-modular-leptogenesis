"""Pre-flight check 2: reproduce King, Molina Sedgwick & Rowley, arXiv:1808.01005 (JHEP 10 (2018) 184), Table 2/3.
Their published Yukawas (at Lambda_GUT) and RH masses, SM, zero initial abundance, two-flavour analytic efficiency
factors; published Y_B = 0.860e-10 (eta_B = 7.04 Y_B = 6.05e-10). We neglect their RG running (they run to M2), so
O(10%) differences are expected. Their convention is left-right (REAP uses the conjugate), so both lambda and lambda*
are run; the one reproducing their low-energy delta (A: -87 deg, D: -93 deg, quoted for A2/D2) is the consistent one."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code'))
import uls_fix  # noqa
import ulysses
from a5_lepto import angles
v=174.0; w=np.exp(1j*np.pi/3)
cases={'A1':dict(lam=lambda a,b: np.array([[0,b*w],[a,3*b*w],[a,b*w]]),a=0.00817,b=0.215,M=(5.10e10,3.28e14),YB=0.860),
       'D1':dict(lam=lambda a,b: np.array([[b/w,0],[b/w,a],[3*b/w,a]]),a=0.0456,b=0.00117,M=(1.08e10,1.59e12),YB=0.860),
       'A2':dict(lam=lambda a,b: np.array([[0,b*w],[a,3*b*w],[a,b*w]]),a=0.00806,b=0.0830,M=(5.05e10,5.07e13),YB=0.860),
       'D2':dict(lam=lambda a,b: np.array([[b/w,0],[b/w,a],[3*b/w,a]]),a=0.135,b=0.00116,M=(1.06e10,1.36e13),YB=0.861)}
def eta(model,h,M1,M2,init=0):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}; HH=np.zeros((3,3),complex); HH[:,:2]=h
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(HH[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(HH[i,j])
    kw=dict(which_param='manual')
    if model=='2DME': kw['initial_abundance']=init
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))
for k,c in cases.items():
    lam=c['lam'](c['a'],c['b']); M1,M2=c['M']
    for tag,h in [('lambda',lam),('lambda*',lam.conj())]:
        m=-v**2*h@np.diag([1/M1,1/M2])@h.T*1e9*1e3   # meV
        s12,s13,s23,d,wv=angles(m)
        e2=eta('2BE2F',h,M1,M2); e0=eta('2DME',h,M1,M2,0)
        print("%s %-8s delta_ULYSSES %6.1f deg  s12 %.3f s13 %.4f s23 %.3f | eta_B 2BE2F %+.3e  2DME %+.3e  -> Y_B 2BE2F %+.3f, 2DME %+.3f (x1e-10)  published %.3f"%(
            k,tag,d if d<180 else d-360,s12,s13,s23,e2,e0,e2/7.04e-10,e0/7.04e-10,c['YB']),flush=True)
