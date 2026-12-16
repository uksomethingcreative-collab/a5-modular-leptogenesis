import numpy as np, itertools
from a5_cases import cases, Ul, mnu
from a5_mix import angles
for k,c in cases.items():
    p=c['pred']; res=[]
    m0,Ya,Ys=mnu(c,False); U=Ul[c['L']]
    for conj in [False,True]:
        m=m0.conj() if conj else m0
        for which,A in [('Ud',U.conj().T),('UT',U.T),('U',U),('Uc',U.conj())]:
            for perm in itertools.permutations(range(3)):
                B=np.eye(3)[list(perm)]@A; mm=B@m@B.T
                s12,s13,s23,d,_=angles(mm)
                dd=min(abs(d-p['d']*180),360-abs(d-p['d']*180))
                score=((s12-p['s12'])/0.003)**2+((s13-p['s13'])/0.0003)**2+((s23-p['s23'])/0.003)**2+(dd/3)**2
                res.append((score,conj,which,perm,s12,s13,s23,d))
    res.sort(key=lambda r:r[0])
    r=res[0]; print(k,"conj=%s %-3s %s score %.2f | s12 %.4f s13 %.5f s23 %.3f d %.1f | paper %.3f %.5f %.3f %.1f"%(r[1],r[2],r[3],r[0],*r[4:],p['s12'],p['s13'],p['s23'],p['d']*180))
