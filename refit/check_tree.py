import json,numpy as np
from joint import Case, gut_lambda, etaB
R={**json.load(open('fit_V_VI_VII_VIII.json')),**json.load(open('fit_II_I_III_IV_IX.json'))}
for k in ['II','III','I','IV','V']:
    r=[x for x in R[k]['runs'] if 'chi2' in x][0]; C=Case(k); c=dict(C.c0)
    # tree-level, paper's own parameters, same M1 and x, 2DME from zero and 2BE2F
    Ml=r['M1'] if r['x']<1 else r['M1']  # M1 is lighter; gut_lambda takes Ml = M_atm when x>=1, M_sol when x<1
    lam,Ms=gut_lambda(c,C.B,C.conj,Ml,r['x'])
    o,res=C.low(r['ma'],r['r'],r['eta'],Ml,r['x']); L,d,_,_=res['at_M2']
    print(k,'x',r['x'],'M1 %.2e'%r['M1'],'| tree 2DME %.2e 2BE2F %.2e | run 2DME %.2e 2BE2F %.2e thermal %.2e'%(
        etaB(lam,*Ms),etaB(lam,*Ms,model='2BE2F'),etaB(L,d[0],d[1]),etaB(L,d[0],d[1],model='2BE2F'),etaB(L,d[0],d[1],init=1)),flush=True)
