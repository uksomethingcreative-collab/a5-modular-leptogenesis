import sys, numpy as np, itertools
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from a5_cases import cases, mnu, Ul
from a5_cases_extra import cases_extra
from a5_lepto import basis
allc=dict(cases); allc.update(cases_extra)
order=['I','II','III','IV','V','VI','VII','VIII','IX']
def lowmat(k):
    c=allc[k]; sc,perm,conj,B,_=basis(c)
    m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
    return mm,perm,conj
def myangles(m):
    # independent: SVD/Takagi. m = U D U^T -> m m^dag = U D^2 U^dag ; sort ascending masses
    H=m@m.conj().T; w,U=np.linalg.eigh(H); idx=np.argsort(w); U=U[:,idx]
    s13sq=abs(U[0,2])**2; s12sq=abs(U[0,1])**2/(1-s13sq); s23sq=abs(U[1,2])**2/(1-s13sq)
    J=np.imag(U[0,0]*U[1,1]*np.conj(U[0,1])*np.conj(U[1,0]))
    return s12sq,s13sq,s23sq,J,np.sqrt(np.abs(w[idx]))
