import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from a5h import *
import itertools, json
res={}
for k,cs in cases.items():
    for Mlight,R in itertools.product([1e11,3e11,1e12],[2,5,0.3]):
        Matm,Msol=(Mlight,R*Mlight) if R>=1 else (Mlight/R,Mlight)
        h,M1,M2=ordered(uly_h(cs,Matm,Msol),Matm,Msol)
        out=[run(h,M1,M2,mod,init)[0] for mod,init in [('2DME',0),('2DME',1),('2BE2F',0)]]
        res[f"{k}|{Mlight:.0e}|{R}"]=out
        print(f"{k:5s} M1={Mlight:.0e} Msol/Matm={R:<4} EtaB 2DME(0)={out[0]:+.2e} 2DME(th)={out[1]:+.2e} 2BE2F(0)={out[2]:+.2e}",flush=True)
json.dump(res,open('grid.json','w'))
