"""Joint high-scale fit of the A5 cases, in the spirit of King, Molina Sedgwick & Rowley (arXiv:1808.01005):
parameters (m_a, r, eta) of each case and the heavy masses are defined at Lambda_GUT = 2e16 GeV; the SM + 2 RHN
one-loop RGEs (preflight/king2018_running.py, checked against PyR@TE 3) run them to M_Z with threshold matching;
eta_B is computed by ULYSSES (2DME unless stated) from the Yukawas run down to M2. Today's measured SM inputs."""
import sys, os, numpy as np, warnings, time
warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..')
for d in ('code','preflight'): sys.path.insert(0,os.path.join(R,d))
import uls_fix  # noqa: applies the 2BE2F fix (does not affect 2DME)
import ulysses
from a5_cases import cases, mnu
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix, angles
import king2018_running as KR
ALL=dict(cases); ALL.update(cases_extra)
LG=2e16; ETA_OBS=6.12e-10
D=dict(s12=(0.3036,0.0064),s13=(0.02215,0.00058),dm21=(7.388e-5,0.11e-5),dm31=(2.513e-3,0.020e-3))

def gut_lambda(c,B,conj,Ml,x):
    """3x2 Yukawa at the GUT scale, columns ordered lighter first; returns lam, (M1,M2)."""
    Ma,Ms=(Ml,x*Ml) if x>=1 else (Ml/x,Ml)
    ca,cs=h_matrix(c,B,conj,Ma,Ms)
    if Ma<=Ms: return np.column_stack([ca,cs]),(Ma,Ms)
    return np.column_stack([cs,ca]),(Ms,Ma)

class Case:
    def __init__(self,k):
        self.k=k; self.c0=ALL[k]; sc,perm,conj,B,_=basis(self.c0); self.B,self.conj=B,conj
        self.sm=None
    def sm_gut(self,lam,Ms):
        target=KR.SMZ.copy(); sm=KR.sm_up(LG,target)
        for it in range(2):
            r=KR.run_down(lam,Ms,LG,sm); ye=np.sqrt(np.linalg.eigvalsh(r['Ye'].conj().T@r['Ye']))
            cur=dict(g1=r['g'][0],g2=r['g'][1],g3=r['g'][2],yt=r['Yu'][0],yc=r['Yu'][1],yb=r['Yd'][0],ye=ye[0],ymu=ye[1],ytau=ye[2],lH=r['lH'])
            target={q:target[q]*KR.SMZ[q]/cur[q] for q in target}; sm=KR.sm_up(LG,target)
        self.sm=sm
    def low(self,ma,r,eta,Ml,x):
        c=dict(self.c0,ma=ma,r=r,eta=eta); lam,Ms=gut_lambda(c,self.B,self.conj,Ml,x)
        if self.sm is None: self.sm_gut(lam,Ms)
        res=KR.run_down(lam,Ms,LG,self.sm); o=KR.pmns_obs(res['kap'],res['Ye'])
        return o,res
    def tree(self,ma,r,eta):
        c=dict(self.c0,ma=ma,r=r,eta=eta); m,_,_=mnu(c,False); mm=self.B@m@self.B.T; mm=mm.conj() if self.conj else mm
        s12,s13,s23,d,w=angles(mm); w=np.sort(w)*1e-3
        return dict(s12=s12,s13=s13,s23=s23,delta=d,dm21=w[1]**2-w[0]**2,dm31=w[2]**2-w[0]**2)

def chi2(o):
    v=dict(s12=np.sin(np.radians(o['t12']))**2,s13=np.sin(np.radians(o['t13']))**2,dm21=o['dm21'],dm31=o['dm31'])
    return sum(((v[q]-D[q][0])/D[q][1])**2 for q in D)

def etaB(lamU,M1,M2,model='2DME',init=0):
    h=np.zeros((3,3),complex); h[:,0]=lamU[:,0]; h[:,1]=lamU[:,1]
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    kw=dict(which_param='manual',initial_abundance=init) if init else dict(which_param='manual')
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))

if __name__=="__main__":
    # validation: with running switched off (tree level) pmns_obs must reproduce a5_lepto.angles
    for k in ('V','I','IX'):
        C=Case(k); c=C.c0; t=C.tree(c['ma'],c['r'],c['eta'])
        lam,Ms=gut_lambda(c,C.B,C.conj,1e11,0.1 if k!='I' else 10)
        m=-(174.0**2)*lam@np.diag(1/np.array(Ms))@lam.T
        o=KR.pmns_obs(-4*m/KR.V246**2,np.diag([1e-6,1e-4,1e-2]).astype(complex))
        print(k,"tree angles(): s12 %.4f s23 %.4f d %.1f | pmns_obs on lam: s12 %.4f s23 %.4f d %.1f  dm31 %.3e vs %.3e"%(
            t['s12'],t['s23'],t['delta'],np.sin(np.radians(o['t12']))**2,np.sin(np.radians(o['t23']))**2,o['delta']%360,t['dm31'],o['dm31']*(174.0/174.0)**2))
    t0=time.time(); C=Case('V'); c=C.c0; lam,Ms=gut_lambda(c,C.B,C.conj,1e11,0.1)
    print("eta_B tree-level Yukawas, V at M_sol=1e11,x=0.1: %.3e (%.1fs)"%(etaB(lam,*Ms),time.time()-t0))
    t0=time.time(); o,res=C.low(c['ma'],c['r'],c['eta'],1e11,0.1); print("run_down %.2fs"%(time.time()-t0), {q:round(float(o[q]),4) for q in ('t12','t13','t23','delta')}, "dm31 %.3e"%o['dm31'])
