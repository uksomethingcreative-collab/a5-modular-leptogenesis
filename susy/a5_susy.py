import numpy as np, sys, json, warnings, time; warnings.filterwarnings("ignore")
import os; _h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); sys.path.insert(0,os.path.join(_h,'..','code'))
from a5_cases import cases
from a5_lepto import basis, h_matrix
from susy_uls import run
obs=6.1e-10
xs=[0.1,0.3,0.5,0.7,1.5,2,3,5,10]; M1s=[1e10,3e10,1e11,3e11,1e12]
out={}
t0=time.time()
for k,c in cases.items():
    sc,perm,conj,B,_=basis(c)
    out[k]={}
    for x in xs:
        for M1 in M1s:
            Matm,Msol=(M1,M1*x) if x>=1 else (M1/x,M1)
            ca,cs=h_matrix(c,B,conj,Matm,Msol)
            cols=(ca,cs) if Matm<=Msol else (cs,ca); Ma,Mb=min(Matm,Msol),max(Matm,Msol)
            h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
            row={}
            row['SM'],_=run(h,Ma,Mb,susy=False,model='2BE2F')
            for tb in [5,30]:
                row['S%d'%tb],row['m%d'%tb]=run(h,Ma,Mb,susy=True,tanb=tb)
            out[k]['%g|%g'%(x,M1)]={kk:(float(np.real(v)) if not isinstance(v,str) else v) for kk,v in row.items()}
    print(k,"done %.0fs"%(time.time()-t0),flush=True)
json.dump(out,open(os.path.join(_h,'a5_susy_scan.json'),'w'),indent=0)
# summary: minimal M1 with right sign and >= obs
def minM(k,x,key):
    for M1 in M1s:
        v=out[k]['%g|%g'%(x,M1)][key]
        if v>=obs: return M1
    return None
print("\nmin lighter-N mass (GeV) giving eta_B >= 6.1e-10 with right sign; '-' = none up to 1e12")
print("case  x   :   SM(2BE2F)   SUSY tb=5   SUSY tb=30")
for k in out:
    for x in xs:
        r=[minM(k,x,kk) for kk in ['SM','S5','S30']]
        print("%-4s %4g :  %s"%(k,x,"   ".join(("%9.0e"%m if m else "        -") for m in r)))
