from common import *
import json, ulysses.etab2BE2F as m2, time
from t2_scan import fixed_RHS, orig
from susy_uls import run
J=json.load(open(R+'/susy/a5_susy_scan.json'))
xs=[0.1,0.3,0.5,0.7,1.5,2,3,5,10]; M1s=[1e10,3e10,1e11,3e11,1e12]
m2.fast_RHS=fixed_RHS
F={}
for k in cases:
    F[k]={}
    for x in xs:
        for M1 in M1s:
            h,Ma,Mb=build_h(k,x,M1)
            r={'SM':run(h,Ma,Mb,susy=False,model='2BE2F')[0].real,'S5':run(h,Ma,Mb,susy=True,tanb=5)[0].real,'S30':run(h,Ma,Mb,susy=True,tanb=30)[0].real}
            F[k]['%g|%g'%(x,M1)]=r
json.dump(F,open('fixed_scan.json','w'))
def minM(D,k,x,key):
    for M1 in M1s:
        if D[k]['%g|%g'%(x,M1)][key]>=6.1e-10: return '%.0e'%M1
    return '-'
print("case x | JSON: SM S5 S30 | eps_ee-fixed: SM S5 S30")
for k in cases:
    for x in xs:
        print(k,x,'|',*[minM(J,k,x,kk) for kk in ['SM','S5','S30']],'|',*[minM(F,k,x,kk) for kk in ['SM','S5','S30']])
