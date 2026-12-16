"""v1.4: resonant leptogenesis for the nine JUNO-compatible A5 cases.
Near-degenerate heavy neutrinos (d = (M_heavy - M_light)/M_light), both orderings, ULYSSES 2RESsp and 2RESmix
(2RES itself is flagged 'Buggy' in ULYSSES's __init__). Right sign = eta_B > 0 (same convention as v1)."""
import numpy as np, warnings, json, sys, os; warnings.filterwarnings("ignore")
import ulysses
from a5_cases import cases
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix
allc=dict(cases); allc.update(cases_extra); order=['I','II','III','IV','V','VI','VII','VIII','IX']
obs=6.1e-10
def eta(model,c,B,conj,Mlight,d,lighter):
    Ma,Ms=(Mlight,Mlight*(1+d)) if lighter=='atm' else (Mlight*(1+d),Mlight)
    ca,cs=h_matrix(c,B,conj,Ma,Ms); cols=(ca,cs) if lighter=='atm' else (cs,ca)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    p={'m':-30,'M1':np.log10(Mlight),'M2':np.log10(Mlight*(1+d)),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u=ulysses.selectModel(model,which_param='manual'); u.setParams(p); return float(np.real(u.EtaB))
if __name__=="__main__":
    Ms=[1e3,1e4,1e6,1e8]; ds=[1e-12,1e-10,1e-8,1e-6,1e-4]
    out={}
    for k in order:
        c=allc[k]; sc,perm,conj,B,_=basis(c); out[k]={}
        for lighter in ['sol','atm']:
            G={m:[[eta(m,c,B,conj,M,d,lighter) for d in ds] for M in Ms] for m in ['2RESsp','2RESmix']}
            out[k][lighter]=G
            sp=np.array(G['2RESsp']); mx=np.array(G['2RESmix'])
            sgn_sp=np.sign(sp); sgn_mx=np.sign(mx)
            agree=(sgn_sp==sgn_mx).all()
            ok=(sp>=obs)&(mx>=obs)
            lowM=min([Ms[i] for i in range(len(Ms)) if ok[i].any()],default=None)
            print("%-4s %s-lighter: sign %s (solvers agree on all %d points: %s); viable in both at M_light >= %s; max eta %.1e"%(
                k,lighter,"+" if (sp>0).all() else ("-" if (sp<0).all() else "mixed"),sp.size,agree,("%.0e"%lowM) if lowM else "none",sp.max()),flush=True)
    json.dump({'Ms':Ms,'ds':ds,'res':out},open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','a5_resonant.json'),'w'))
