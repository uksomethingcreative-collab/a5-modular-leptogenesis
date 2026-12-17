import sys, copy; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mine import *
rng=np.random.default_rng(1)
M0=1e6
for k in order:
    c0=allc[k]; sc,perm,conj,B,_=basis(c0)   # keep basis fixed
    n=0; flips=0
    for s in range(40):
        c=copy.deepcopy(c0); f=0.02
        c['r']*=1+f*rng.uniform(-1,1); c['eta']*=1+f*rng.uniform(-1,1)
        c['Ya']=[c['Ya'][0]]+[x*(1+f*rng.uniform(-1,1))*np.exp(1j*np.pi*f*rng.uniform(-1,1)) for x in c['Ya'][1:]]
        c['Ys']=[c['Ys'][0]]+[x*(1+f*rng.uniform(-1,1))*np.exp(1j*np.pi*f*rng.uniform(-1,1)) for x in c['Ys'][1:]]
        ca,cs=h_matrix(c,B,conj,M0,M0); h0=np.column_stack([ca,cs])
        hM,dl=rge_simple(h0,M0,'MSSM',30); Ms,ev,R=takagi2(dl,M0); e=solve(hM@R,Ms[0],Ms[1],ev[1]-ev[0])
        n+=1; flips+= (np.sign(e)!=(1 if k in ['I','III','IV','V','VII','VIII'] else -1))
    print(k,"sign flips under +-2%% input perturbations (moduli, phases ±0.02pi, r, eta): %d/%d"%(flips,n),flush=True)
