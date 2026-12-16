import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
import mysolver as ms
from mysolver import *
import copy
right={'II':'sol','IX':'atm','III':'atm','VII':'sol'}
M,d=1e6,1e-8
m0=ms.mstar
for k in right:
    h,Ms=build_h(k,M,d,right[k])
    out=[]
    for lab,kw,ks in [("base",{},1),("spect",{'spect':True},1),("osc",{'osc':True},1),("thermal",{'thermal':True},1),("Kx0.5",{},0.5),("Kx2",{},2),("Kx4",{},4),("Kx0.25",{},0.25)]:
        ms.mstar=m0/ks
        et,fl,_=ms.solve(h,Ms,ret_flav=True,**kw)
        out.append("%s %+.2e (e/mutau %.2f)"%(lab,et,abs(fl[0])/abs(fl[1]+fl[2]) if np.sign(fl[0])!=np.sign(fl[1]+fl[2]) else -1))
    ms.mstar=m0
    print(k,right[k]+"-lighter |"," | ".join(out),flush=True)
# parameter perturbation for II and IX
from a5_resonant import allc
import a5_resonant
rng=np.random.default_rng(1)
for k in ['II','IX']:
    signs=[];ratios=[]
    c0=copy.deepcopy(allc[k])
    for t in range(40):
        c=copy.deepcopy(c0)
        c['eta']=c0['eta']+rng.normal(0,0.02); c['r']=c0['r']*(1+rng.normal(0,0.02))
        c['Ya']=[x*(1+rng.normal(0,0.01))*np.exp(1j*rng.normal(0,0.02)) if i>0 else x for i,x in enumerate(c0['Ya'])]
        c['Ys']=[x*(1+rng.normal(0,0.01))*np.exp(1j*rng.normal(0,0.02)) if i>0 else x for i,x in enumerate(c0['Ys'])]
        a5_resonant.allc[k]=c; ms.allc[k]=c
        h,Ms=build_h(k,M,d,{'II':'sol','IX':'atm'}[k])
        et,fl,_=ms.solve(h,Ms,ret_flav=True); e,_=ms.eps_PU(h,Ms)
        signs.append(np.sign(et)); ratios.append(abs(fl[0])/abs(fl[1]+fl[2]))
    a5_resonant.allc[k]=c0; ms.allc[k]=c0
    print(k,"perturbed inputs (eta+-0.02, r+-2%%, Y entries 1%%/0.02 rad): matter in %d/40, e/(mu+tau) ratio range %.2f-%.2f"%(sum(s>0 for s in signs),min(ratios),max(ratios)))
