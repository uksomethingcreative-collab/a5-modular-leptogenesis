"""Decompose ULYSSES 3DMEsct: it differs from 3DME only by (a) D1 -> DS (scatterings in production and in the CP source)
and (b) W1 -> scat(z)*W1 (scatterings in washout). Switch each on separately. Also apply them only for z >= z0
(T <= M1/z0) to test sensitivity to the high-temperature region where the BDP fits are least reliable."""
import json, numpy as np, ulysses
from ulysses.etab3DMEsct import EtaB_3DMEsct
from joint import Case
class Split(EtaB_3DMEsct):
    useDS=True; useW=True; z0=0.0
    def RHS(self,y0,zzz,ETA,_C,K,_W):
        k1,k2,k3=K
        if zzz!=self._currz or zzz==self.zmin:
            on = zzz>=self.z0
            self._d1=np.real(self.DS(k1,zzz)) if (self.useDS and on) else np.real(self.D1(k1,zzz))
            self._w1=(self.scat(zzz) if (self.useW and on) else 1.0)*np.real(self.W1(k1,zzz))
            self._d2=np.real(self.D2(k2,zzz)); self._w2=np.real(self.W2(k2,zzz))
            self._d3=np.real(self.D3(k3,zzz)); self._w3=np.real(self.W3(k3,zzz))
            self._n1eq=self.N1Eq(zzz); self._n2eq=self.N2Eq(zzz); self._n3eq=self.N3Eq(zzz); self._currz=zzz
        from numba.typed import List
        from ulysses.etab3DMEsct import fast_RHS
        C=List(); [C.append(c) for c in _C]; W=List(); [W.append(w) for w in _W]
        return fast_RHS(y0,*ETA,C,W,self._d1,self._d2,self._d3,self._w1,self._w2,self._w3,self._n1eq,self._n2eq,self._n3eq)
def run(L,M1,M2,ds,w,z0=0.0):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':17.0}
    for i in range(3):
        for j in range(3):
            h=L[i,j] if j<2 else 1e-9; p['Y%d%d_mag'%(i+1,j+1)]=abs(h); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h)
    v=ulysses.selectModel('3DMEsct',which_param='manual'); u=Split.__new__(Split); u.__dict__.update(v.__dict__)
    u.useDS,u.useW,u.z0=ds,w,z0; u.setParams(p); return float(np.real(u.EtaB))
R={**json.load(open('fit_V_VI_VII_VIII.json')),**json.load(open('fit_II_I_III_IV_IX.json'))}
for k,xi in [('I',0),('III',0),('IV',1),('V',0),('VII',0)]:
    r=[x for x in R[k]['runs'] if 'chi2' in x][xi]; C=Case(k)
    o,res=C.low(r['ma'],r['r'],r['eta'],r['M1'],r['x']); L,d,_,_=res['at_M2']
    v=[run(L,*d,False,False),run(L,*d,True,False),run(L,*d,False,True),run(L,*d,True,True),run(L,*d,True,True,0.3),run(L,*d,True,True,1.0)]
    print('%-4s none %.2e | production only %.2e | washout only %.2e | both %.2e | both, z>=0.3 %.2e | both, z>=1 %.2e'%(k,*v),flush=True)
