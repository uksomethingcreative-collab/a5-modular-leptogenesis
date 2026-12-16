import json, numpy as np, warnings; warnings.filterwarnings("ignore")
from drive import run, cases
D={t:json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','data')+'/a5_extra_scan_%s.json'%t)) for t in ['dme0','dmeT','be2f']}
lM=np.array(D['dme0']['lM']); xs=D['dme0']['xs']
sel={'V':1/10,'VI':1/3,'I':10,'IV':10}
mx=0; signs=0; n=0
for k,x in sel.items():
    i=[j for j,xx in enumerate(xs) if abs(xx-x)<1e-9][0]
    for t,(mdl,ini) in zip(['dme0','dmeT','be2f'],[('2DME',0),('2DME',1),('2BE2F',0)]):
        for jl,l in enumerate(lM):
            if jl%2: continue
            Ml=min(10**l,x*10**l); mine=run(mdl,ini,cases[k],Ml,x); theirs=D[t]['grid'][k][i][jl]
            r=abs(mine-theirs)/max(abs(theirs),1e-14); mx=max(mx,r); signs+=np.sign(mine)!=np.sign(theirs); n+=1
            if r>1e-3: print("diff",k,t,l,mine,theirs)
print("points",n,"max rel diff %.1e"%mx,"sign disagreements",signs)
