"""Re-derive the robust x-windows for the v1.0 cases (II, III, VII, VIII, IX) with all three treatments, using the
CURRENT (eps_ee-fixed) 2BE2F: 2DME zero start, 2DME thermal start, 2BE2F. Robust = eta_B >= 6.1e-10 in all three at
some M_lighter <= 3e12 GeV; reports the smallest M_lighter where all three agree."""
import sys, os, numpy as np, warnings, json; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,os.path.join(H,'..','code'))
from fit_region import etaB, allc, basis
obs=6.1e-10
xs=[1/100,1/30,1/10,1/5,1/3,1/2,1/1.5,1.5,2,3,5,10,30]
Ms=[3e10,1e11,2e11,4e11,1e12,2e12]
out={}
for k in ['II','III','VII','VIII','IX']:
    c=allc[k]; sc,perm,conj,B,_=basis(c); out[k]={}
    for x in xs:
        rows=[]
        for M in Ms:
            r=(etaB('2DME',0,c,B,conj,x,M),etaB('2DME',1,c,B,conj,x,M),etaB('2BE2F',0,c,B,conj,x,M))
            rows.append(r)
        ok=[M for M,r in zip(Ms,rows) if all(v>=obs for v in r)]
        out[k][str(x)]=dict(rows=rows,robust_from=(min(ok) if ok else None))
        lab=("1/%g"%(1/x)) if x<1 else "%g"%x
        print("%-4s x=%-6s robust from %s"%(k,lab,("%.0e"%min(ok)) if ok else "-"),"  [2DME0,2DMEth,2BE2F at 1e11: %+.1e %+.1e %+.1e]"%rows[1],flush=True)
json.dump(out,open(os.path.join(H,'robust_windows.json'),'w'))
