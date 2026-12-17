import json, numpy as np, ulysses
from joint import Case
R={**json.load(open('fit_V_VI_VII_VIII.json')),**json.load(open('fit_II_I_III_IV_IX.json'))}
for k,xi in [('I',0),('III',0),('IV',1),('IV',0),('V',0),('VI',0),('VII',0),('VIII',0),('II',0),('IX',0)]:
    r=[x for x in R[k]['runs'] if 'chi2' in x][xi]; C=Case(k)
    o,res=C.low(r['ma'],r['r'],r['eta'],r['M1'],r['x']); L,d,_,_=res['at_M2']
    p={'m':-30,'M1':np.log10(d[0]),'M2':np.log10(d[1]),'M3':18.5}
    for i in range(3):
        for j in range(3):
            h=L[i,j] if j<2 else 0; p['Y%d%d_mag'%(i+1,j+1)]=abs(h); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h)
    u=ulysses.selectModel('2DME',which_param='manual'); u.setParams(p); u.EtaB
    K1=np.real(u.k1); K2=np.real(u.k2)
    # flavoured projections for N1
    P=[abs(L[a,0])**2/np.sum(abs(L[:,0])**2) for a in range(3)]
    print('%-4s x=%-5g K1 %6.1f  K2 %6.1f  K1 split e/mu/tau %.2f/%.2f/%.2f'%(k,r['x'],K1,K2,*P))
