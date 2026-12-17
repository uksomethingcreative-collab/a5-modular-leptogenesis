"""Effect of Delta L = 1 scatterings: ULYSSES 3DMEsct with the third heavy neutrino decoupled (M3 = 10^17 GeV, Yukawa 1e-9),
compared with 3DME (same, no scatterings) and 2DME. Same points as flavour_check.py."""
import json, numpy as np, ulysses
from joint import Case
def run(model,L,M1,M2,init=0):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':17.0}
    for i in range(3):
        for j in range(3):
            h=L[i,j] if j<2 else 1e-9
            p['Y%d%d_mag'%(i+1,j+1)]=abs(h); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h)
    kw=dict(which_param='manual'); 
    if init: kw['initial_abundance']=init
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))
R={**json.load(open('fit_V_VI_VII_VIII.json')),**json.load(open('fit_II_I_III_IV_IX.json'))}
for k,xi in [('I',0),('III',0),('IV',1),('IV',0),('V',0),('VII',0),('II',0)]:
    r=[x for x in R[k]['runs'] if 'chi2' in x][xi]; C=Case(k)
    o,res=C.low(r['ma'],r['r'],r['eta'],r['M1'],r['x']); L,d,_,_=res['at_M2']
    a=run('2DME',L,*d); b=run('3DME',L,*d); c=run('3DMEsct',L,*d); e=run('3DMEsct',L,*d,init=1)
    print('%-4s x=%-5g M1=%.2e  2DME %.2e  3DME(N3 off) %.2e  3DMEsct %.2e  3DMEsct thermal %.2e  sct/noscat %.2f'%(k,r['x'],d[0],a,b,c,e,c/b),flush=True)
