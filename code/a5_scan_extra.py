"""v1.2 scan: leptogenesis for A5 cases I, IV, V, VI. Same grid as a5_scan.py.
Setups: 2DME zero initial N abundance, 2DME thermal, 2BE2F (with the ULYSSES eps_ee fix, uls_fix)."""
import numpy as np, warnings, time, json, sys
warnings.filterwarnings("ignore")
import uls_fix  # noqa: F401
import ulysses
from a5_cases_extra import cases_extra as cases
from a5_lepto import basis, h_matrix
obs=6.1e-10
lM=np.arange(9.5,13.76,0.25)
xs=[1/1000,1/100,1/30,1/10,1/5,1/3,1/2,1/1.5,1.5,2,3,5,10,30,100,1000]
def eta(model,init,c,B,conj,Ma,Ms):
    ca,cs=h_matrix(c,B,conj,Ma,Ms)
    cols,M1,M2=((ca,cs),Ma,Ms) if Ma<=Ms else ((cs,ca),Ms,Ma)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    kw=dict(which_param='manual')
    if model=='2DME': kw['initial_abundance']=init
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))
tag=sys.argv[1]; model,init={'dme0':('2DME',0),'dmeT':('2DME',1),'be2f':('2BE2F',0)}[tag]
out={}; t0=time.time()
for k,c in cases.items():
    sc,perm,conj,B,_=basis(c); G=[]
    for x in xs:
        G.append([eta(model,init,c,B,conj,10**l,x*10**l) for l in lM])
    out[k]=G; G=np.array(G)
    ok=G>=obs; Ml=np.array([[min(10**l,x*10**l) for l in lM] for x in xs])
    print("%-3s [%s] viable %d/%d  min M_lighter %s  (%.0fs)"%(k,tag,ok.sum(),ok.size,("%.1e"%Ml[ok].min()) if ok.any() else "none",time.time()-t0),flush=True)
json.dump({'lM':list(lM),'xs':xs,'grid':out},open('../data/a5_extra_scan_%s.json'%tag,'w'))
