import sys, numpy as np, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from a5h import uly_h, run, ordered, cases as mycases
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','code'))
import importlib.util
spec=importlib.util.spec_from_file_location('tl',__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','code','a5_lepto.py')); tl=importlib.util.module_from_spec(spec); spec.loader.exec_module(tl)
for k in mycases:
    c=tl.cases[k]; sc,perm,conj,B,_=tl.basis(c)
    ca,cs=tl.h_matrix(c,B,conj,1e11,3e11); ht=np.stack([ca,cs],1)
    hm=uly_h(mycases[k],1e11,3e11)
    # compare invariants: |h| rows (allow row permutation), and rephasing invariants
    Ht=ht.conj().T@ht; Hm=hm.conj().T@hm
    def inv(h): # rephasing-invariant flavoured CP quantity Im[h_a1^* h_a2 (h^dag h)_12] per flavour
        H=h.conj().T@h; return np.array([np.imag(np.conj(h[a,0])*h[a,1]*H[0,1]) for a in range(3)])
    print(k,'perm',perm,'conj',conj,'| hdag h equal:',np.allclose(Ht,Hm,rtol=2e-3,atol=1e-12),
          '| |h| rows team',np.round(abs(ht[:,0])*1e3,4),'mine',np.round(abs(hm[:,0])*1e3,4),
          '| flavCP team',np.round(inv(ht)*1e9,4),'mine',np.round(inv(hm)*1e9,4))
