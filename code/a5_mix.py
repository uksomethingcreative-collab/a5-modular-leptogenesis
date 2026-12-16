import numpy as np, itertools
from a5_cases import cases, Ul, mnu
pi=np.pi
def angles(m):
    w,U=np.linalg.eigh(m@m.conj().T)
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2); s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    c12,c23=np.sqrt(1-s12**2),np.sqrt(1-s23**2)
    J=np.imag(U[1,2]*U[0,1]*np.conj(U[1,1])*np.conj(U[0,2]))
    sd=J/(c12*s12*c23*s23*c13**2*s13)
    cd=(abs(U[2,0])**2-(s12*s23)**2-(c12*c23*s13)**2)/(2*s12*s23*c12*c23*s13)
    d=np.degrees(np.arctan2(sd,cd))%360
    return s12**2,s13**2,s23**2,d,U
def transform(c,which,perm):
    m,Ya,Ys=mnu(c,False); U=Ul[c['L']]
    A={'Ud':U.conj().T,'UT':U.T,'U':U,'Uc':U.conj()}[which]
    Pm=np.eye(3)[list(perm)]
    B=Pm@A
    return B@m@B.T, B@Ya, B@Ys
best={}
if __name__=="__main__":
  for k,c in cases.items():
    p=c['pred']; res=[]
    for which in ['Ud','UT','U','Uc']:
        for perm in itertools.permutations(range(3)):
            mm,_,_=transform(c,which,perm)
            s12,s13,s23,d,_=angles(mm)
            dd=min(abs(d-p['d']*180),360-abs(d-p['d']*180))
            score=((s12-p['s12'])/0.003)**2+((s13-p['s13'])/0.0003)**2+((s23-p['s23'])/0.003)**2+(dd/3)**2
            res.append((score,which,perm,s12,s13,s23,d))
    res.sort()
    for r in res[:2]:
        print(k,"%-3s %s  score %.2f  s12 %.4f s13 %.5f s23 %.3f d %.1f   paper: %.3f %.5f %.3f %.1f"%(r[1],r[2],r[0],*r[3:],p['s12'],p['s13'],p['s23'],p['d']*180))
