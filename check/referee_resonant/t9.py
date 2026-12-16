import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
import mysolver as ms, numpy as np, copy, a5_resonant
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
rng=np.random.default_rng(1); M,d=1e6,1e-8
for k in right:
    c0=copy.deepcopy(ms.allc[k]); signs=[]; flipe=0
    h,Ms=ms.build_h(k,M,d,right[k]); e0,_=ms.eps_PU(h,Ms); se=np.sign(e0[:,0].sum())
    for t in range(40):
        c=copy.deepcopy(c0)
        c['eta']=c0['eta']+rng.normal(0,0.02); c['r']=c0['r']*(1+rng.normal(0,0.02))
        c['Ya']=[x*(1+rng.normal(0,0.01))*np.exp(1j*rng.normal(0,0.02)) if i>0 else x for i,x in enumerate(c0['Ya'])]
        c['Ys']=[x*(1+rng.normal(0,0.01))*np.exp(1j*rng.normal(0,0.02)) if i>0 else x for i,x in enumerate(c0['Ys'])]
        a5_resonant.allc[k]=c; ms.allc[k]=c
        h,Ms=ms.build_h(k,M,d,right[k]); et=ms.solve(h,Ms); e,_=ms.eps_PU(h,Ms)
        signs.append(et>0); flipe+= np.sign(e[:,0].sum())!=se
    a5_resonant.allc[k]=c0; ms.allc[k]=c0
    print(k,"matter in %d/40 perturbed points; eps_e sign flipped in %d"%(sum(signs),flipe),flush=True)
