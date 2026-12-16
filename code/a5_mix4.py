import numpy as np, itertools
from a5_cases import cases, Ul, mnu
from a5_mix import angles
from a5_mix3 import B_of
ph=[np.exp(1j*np.pi*k/5) for k in range(10)]
for k,c in cases.items():
    m,Ya,Ys=mnu(c,False); p=c['pred']; best=[]
    for a,b in itertools.product(range(10),repeat=2):
        D=np.diag([1,ph[a],ph[b]])        # A5-basis phase ambiguity (equivalent to U_l column-phase error)
        B=B_of(c,True)@D; s12,s13,s23,d,U=angles(B@m@B.T)
        dd=min(abs(d-p['d']*180),360-abs(d-p['d']*180))
        sc=((s12-p['s12'])/0.003)**2+((s13-p['s13'])/0.0003)**2+((s23-p['s23'])/0.003)**2+(dd/3)**2
        best.append((sc,a,b,s12,s13,s23,d))
    best.sort(); r=best[0]; r0=[x for x in best if x[1]==0 and x[2]==0][0]
    print(k,"best phases (pi/5 units) e:0 mu:%d tau:%d score %.2f | s12 %.4f s13 %.5f s23 %.3f d %.1f | paper d %.1f | no-phase score %.0f"%(r[1],r[2],r[0],*r[3:],p['d']*180,r0[0]))
