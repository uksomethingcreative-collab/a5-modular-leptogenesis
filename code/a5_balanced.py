import numpy as np, warnings, json; warnings.filterwarnings("ignore")
from scipy.optimize import brentq
from a5_lepto import cases, basis, etaB
obs=6.1e-10
Rb={'II':(2.54,1.64),'III':(2.70,0.96),'VII':(2.69,0.95),'VIII':(2.96,4.35),'IX':(2.54,0.90)}
def solve(model,c,B,conj,x):
    g=np.arange(9.5,13.6,0.1); v=[etaB(model,c,B,conj,10**l,x*10**l)[0] for l in g]
    for i in range(len(g)-1):
        if v[i]<obs<=v[i+1]:
            l=brentq(lambda y: etaB(model,c,B,conj,10**y,x*10**y)[0]-obs,g[i],g[i+1],xtol=2e-3); return 10**l
    return None
# summarise viable region from scans
for model in ['2DME','2BE2F']:
    d=json.load(open('../data/a5_scan_%s.json'%model)); lM=np.array(d['lM']); xs=d['xs']
    print("== %s: viable x=M_sol/M_atm values (some M_atm in 10^9.5-10^13.75 gives eta_B>=obs, right sign)"%model)
    for k,G in d['grid'].items():
        G=np.array(G); vx=[("%.3g"%x) for x,row in zip(xs,G) if np.nanmax(row)>=obs]
        print("  %-4s %s"%(k,", ".join(vx)))
print()
for k,c in cases.items():
    sc,perm,conj,B,_=basis(c)
    for lab,x in zip(['unit-norm','raw'],Rb[k]):
        r=[]
        for model in ['2DME','2BE2F']:
            Ma=solve(model,c,B,conj,x); r.append(Ma)
        f=lambda Ma: "none" if Ma is None else "M_atm=%.1e M_sol=%.1e"%(Ma,x*Ma)
        print("%-4s balanced(%s) R=M_sol/M_atm=%.2f | 2DME: %s | 2BE2F: %s"%(k,lab,x,f(r[0]),f(r[1])),flush=True)
