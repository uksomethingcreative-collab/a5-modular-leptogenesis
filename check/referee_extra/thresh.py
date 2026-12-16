import numpy as np, warnings; warnings.filterwarnings("ignore")
from drive import run, cases
obs=6.1e-10
def thr(k,x,mdl,ini,lo=1e10,hi=1e13):
    Ms=np.geomspace(lo,hi,25); v=np.array([run(mdl,ini,cases[k],M,x) for M in Ms])
    ok=np.where(v>=obs)[0]
    if len(ok)==0: return None, v
    j=ok[0]
    if j==0: return Ms[0],v
    # log interp
    a,b=v[j-1],v[j]; t=(obs-a)/(b-a); return Ms[j-1]*(Ms[j]/Ms[j-1])**t, v
for k,x in [('V',0.1),('V',0.5),('VI',1/3),('VI',2/3),('I',1.5),('I',10),('I',30),('IV',1.5),('IV',10),('IV',30)]:
    row=[]
    for mdl,ini in [('2DME',0),('2DME',1),('2BE2F',0),('2BE1F',0)]:
        t,v=thr(k,x,mdl,ini); row.append("%s:%s"%(mdl[1:]+str(ini) if mdl=='2DME' else mdl[1:], "%.2e"%t if t else "none(min %.1e)"%v.min()))
    print("%-3s x=%-5.3g "%(k,x)+"  ".join(row),flush=True)
