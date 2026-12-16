"""Independent reconstruction of A5 cases I, IV, V, VI with the paper's own P_l and the A5 singlet contraction C (2<->3 swap),
Weyl convention U^T m U = diag, U_PMNS = P^T U_l^dag U_nu."""
import numpy as np, itertools, sys
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from a5_cases import Ul          # paper's U_l (Eq 5.12/5.13), checked to diagonalise rho(ST) in rep_check.py
from a5_cases_extra import cases_extra
pi=np.pi; e=lambda x: np.exp(1j*pi*x)
C=np.array([[1,0,0],[0,0,1],[0,1,0]])
Pm={'123':np.eye(3),'231':np.array([[0,1,0],[0,0,1],[1,0,0]]),'321':np.array([[0,0,1],[0,1,0],[1,0,0]]),
   '312':np.array([[0,0,1],[1,0,0],[0,1,0]]),'132':np.array([[1,0,0],[0,0,1],[0,1,0]]),'213':np.array([[0,1,0],[1,0,0],[0,0,1]])}
def takagi(M):
    H=M.conj().T@M; w,W=np.linalg.eigh(H); Dm=W.T@M@W
    U=W*np.exp(-1j*np.angle(np.diag(Dm))/2); return U, np.real(np.diag(U.T@M@U))
def params(U):
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2); s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    c12,c23=np.sqrt(1-s12**2),np.sqrt(1-s23**2)
    J=np.imag(U[0,0]*U[1,1]*np.conj(U[0,1])*np.conj(U[1,0]))
    cd=(abs(U[1,0])**2-(s12*c23)**2-(c12*s23*s13)**2)/(2*s12*c23*c12*s23*s13)
    sd=J/(s12*c12*s23*c23*s13*c13**2)
    return s12**2,s13**2,s23**2,(np.arctan2(sd,np.clip(cd,-1,1))%(2*pi))/pi
def mflav(c,P,useC=True,Ya=None):
    Ya=np.array(c['Ya'] if Ya is None else Ya,complex); Ys=np.array(c['Ys'],complex)
    if useC: Ya,Ys=C@Ya,C@Ys
    m=c['ma']*np.outer(Ya,Ya)+c['ma']*c['r']*e(c['eta'])*np.outer(Ys,Ys)
    W=Ul[c['L']]@Pm[P]; return W.T@m@W
def predict(c,P,useC=True,Ya=None):
    mf=mflav(c,P,useC,Ya); U,d=takagi(mf); s12,s13,s23,dl=params(U)
    return dict(s12=s12,s13=s13,s23=s23,d=dl,m2=d[1],m3=d[2],mbb=abs(mf[0,0]),m1=d[0])
def score(p,t): 
    dd=min(abs(p['d']-t['d']),2-abs(p['d']-t['d']))
    return ((p['s12']-t['s12'])/0.003)**2+((p['s13']-t['s13'])/0.0003)**2+((p['s23']-t['s23'])/0.003)**2+(dd/0.01)**2
if __name__=="__main__":
    for k,c in cases_extra.items():
        t=c['pred']; print("=== case",k,"L",c['L'],"paper P",c['P'])
        p=predict(c,c['P']); print("  paper P + C : s12 %.4f s13 %.5f s23 %.4f d/pi %.4f m1 %.1e m2 %.3f m3 %.3f mbb %.3f sum %.2f | paper %.3f %.5f %.3f %.3f %.3f %.3f %.3f"%(
            p['s12'],p['s13'],p['s23'],p['d'],p['m1'],p['m2'],p['m3'],p['mbb'],p['m1']+p['m2']+p['m3'],t['s12'],t['s13'],t['s23'],t['d'],t['m2'],t['m3'],t['mbb']))
        res=[]
        for P in Pm:
            for useC in (True,False):
                pp=predict(c,P,useC); res.append((score(pp,t),P,useC,pp))
        res.sort(key=lambda r:r[0])
        for sc,P,useC,pp in res[:4]: print("   alt P %s C=%s score %8.2f  s12 %.3f s13 %.4f s23 %.3f d/pi %.3f"%(P,useC,sc,pp['s12'],pp['s13'],pp['s23'],pp['d']))
