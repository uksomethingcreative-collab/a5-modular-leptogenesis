# eta is exactly linear in M1 at fixed x within one flavour regime (verified in scan), so M1_min can be solved exactly.
from common import *
import json, ulysses.etab2BE2F as m2
from t2_scan import fixed_RHS, orig
from susy_uls import run
obs=6.1e-10
def slope(k,x,susy,tb,model):
    h,Ma,Mb=build_h(k,x,1e11); return run(h,Ma,Mb,susy=susy,tanb=tb,model=model)[0].real/1e11
def mmin(k,x,susy,tb):
    if not susy:
        s=slope(k,x,False,0,'2BE2F'); m=obs/s if s>0 else np.inf
        return m if 1e9<m<=1e12 else (np.inf if m>1e12 or m<0 else m)
    lo,hi=(1+tb**2)*1e9,(1+tb**2)*1e12
    s3=slope(k,x,True,tb,'2BE3F'); s2=slope(k,x,True,tb,'2BE2F')
    c=[]
    if s3>0 and obs/s3<lo: c.append(obs/s3)
    if s2>0: c.append(max(obs/s2,lo))
    c=[v for v in c if v<=1e12]
    return min(c) if c else np.inf
rows=[('II',0.1),('II',0.3),('II',0.5),('II',0.7),('II',2),('III',2),('III',5),('VII',0.1),('VII',0.3),('VII',0.5),('VIII',0.1),('VIII',0.3),('VIII',0.5),('IX',0.7)]
f=lambda v:'   -   ' if not np.isfinite(v) else '%.2e'%v
for lab,fn in [('ULYSSES 3.0.2 as shipped',orig),('2BE2F with eps_ee restored',fixed_RHS)]:
    m2.fast_RHS=fn; print('\n',lab,'\ncase x   SM       tb5      tb30')
    for k,x in rows: print('%-4s %-4g %s %s %s'%(k,x,f(mmin(k,x,False,0)),f(mmin(k,x,True,5)),f(mmin(k,x,True,30))))
