import numpy as np, warnings, sys; warnings.filterwarnings("ignore")
from drive import run, cases
import ulysses
for k in ['I','IV']:
  for x in [10,1.5,100]:
    for tag,model,init in [('dme0','2DME',0),('dmeT','2DME',1),('be1f0','2BE1F',0),('be1fT','2BE1F',1),('be2f','2BE2F',0)]:
        Ms=[1e11,1e12,3e12,1e13,1e14]
        print("%-3s x=%-4g %-6s"%(k,x,tag)+" ".join("%.0e:%+.2e"%(M,run(model,init,cases[k],M,x)) for M in Ms),flush=True)
