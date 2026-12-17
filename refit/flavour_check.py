"""Why do 2DME (three-flavour density matrix, arXiv:1112.4528) and 2BE2F (two-flavour Boltzmann) disagree for I, III, IV?
Scale the tau and mu thermal-width (decoherence) rates in 2DME by a factor f:
  f -> 0    : no flavour decoherence  (should approach the unflavoured answer, 2BE1F)
  f -> large: instant decoherence      (should approach a fully flavoured Boltzmann answer)
If the physical f=1 point sits on a plateau, the DME result is insensitive to the width uncertainty."""
import json, numpy as np, ulysses
from odeintw import odeintw
from ulysses.etab2DME import EtaB_2DME
from joint import Case, etaB
class DMEw(EtaB_2DME):
    wf=(1.0,1.0)
    @property
    def EtaB(self):
        e1,e2=self.epsilon1ab,self.epsilon2ab
        ETA=[np.real(e1(2,2)),np.real(e1(1,1)),np.real(e1(0,0)),e1(2,1),e1(2,0),e1(1,0),
             np.real(e2(2,2)),np.real(e2(1,1)),np.real(e2(0,0)),e2(2,1),e2(2,0),e2(1,0)]
        C=[self.c1a(2),self.c1a(1),self.c1a(0),self.c2a(2),self.c2a(1),self.c2a(0)]
        K=[np.real(self.k1),np.real(self.k2)]
        W=[self.wf[0]*485e-10*self.MP/self.M1, self.wf[1]*1.7e-10*self.MP/self.M1]
        y0=np.array([self.initial_abundance*self.N1Eq(self.zmin)+0j,self.initial_abundance*self.N2Eq(self.zmin)+0j]+[0j]*6,dtype=np.complex128)
        ys,_=odeintw(self.RHS,y0,self.zs,args=(ETA,C,K,W),full_output=1); self.setEvolData(ys); return self.ys[-1][-1]
def params(L,M1,M2):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3):
            h=L[i,j] if j<2 else 0
            p['Y%d%d_mag'%(i+1,j+1)]=abs(h); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h)
    return p
def run(L,M1,M2,f,init=0):
    u=DMEw(); u.wf=f; u.initial_abundance=init
    # mimic selectModel defaults
    v=ulysses.selectModel('2DME',which_param='manual'); u.__dict__.update({k:w for k,w in v.__dict__.items()}); u.wf=f; u.initial_abundance=init
    u.setParams(params(L,M1,M2)); return float(np.real(u.EtaB))
R={**json.load(open('fit_V_VI_VII_VIII.json')),**json.load(open('fit_II_I_III_IV_IX.json'))}
out={}
for k,xi in [('I',0),('III',0),('IV',0),('IV',1),('V',0),('VII',0)]:
    r=[x for x in R[k]['runs'] if 'chi2' in x][xi]; C=Case(k)
    o,res=C.low(r['ma'],r['r'],r['eta'],r['M1'],r['x']); L,d,_,_=res['at_M2']
    row={'x':r['x'],'M1':d[0]}
    row['DME f=1 (check)']=run(L,d[0],d[1],(1,1))
    for f in (0.0,0.1,0.3,3,10,1e3): row['tau,mu x%g'%f]=run(L,d[0],d[1],(f,f))
    row['tau only x0.3/x3']=(run(L,d[0],d[1],(0.3,1)),run(L,d[0],d[1],(3,1)))
    row['2BE1F unflav']=etaB(L,d[0],d[1],model='2BE1F'); row['2BE2F']=etaB(L,d[0],d[1],model='2BE2F'); row['2BE3F']=etaB(L,d[0],d[1],model='2BE3F')
    row['2DME thermal']=etaB(L,d[0],d[1],init=1)
    out['%s x=%g'%(k,r['x'])]=row
    print(k,'x=%g M1=%.2e'%(r['x'],d[0]),' '.join('%s:%s'%(a,('%.2e'%b if np.isscalar(b) else '(%.2e,%.2e)'%b)) for a,b in row.items() if a not in('x','M1')),flush=True)
json.dump(out,open('flavour_check.json','w'),indent=1,default=float)
