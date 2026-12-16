import numpy as np, sys
from a5_cases_extra import cases_extra
from a5_cases import mnu
from a5_lepto import basis, angles
for k,c in cases_extra.items():
    m,_,_=mnu(c,False); w=np.sort(np.sqrt(np.abs(np.linalg.eigvalsh(m@m.conj().T))))
    sc,perm,conj,B,(s12,s13,s23,d,ww)=basis(c); p=c['pred']
    print("%-3s masses %.3f %.3f %.3f (paper m2 %.3f m3 %.3f) | best basis perm %s conj %s score %.2f: s12 %.4f s13 %.5f s23 %.3f d %.1f  paper %.3f %.5f %.3f %.1f"%(
        k,*w,p['m2'],p['m3'],perm,conj,sc,s12,s13,s23,d,p['s12'],p['s13'],p['s23'],p['d']*180))
