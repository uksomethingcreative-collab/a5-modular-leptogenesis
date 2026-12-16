from uly import *
from model import cases, Ul3, Ul3p, P, pi
Cg=np.array([[1,0,0],[0,0,1],[0,1,0]])
def weyl_D(cs, Matm, Msol):
    ma=cs['ma']*1e-12; ms=cs['ma']*cs['r']*1e-12
    da=1j*np.sqrt(ma*Matm)/v*(Cg@cs['Ya'])
    ds=1j*np.exp(1j*pi*cs['eta']/2)*np.sqrt(ms*Msol)/v*(Cg@cs['Ys'])
    W=(Ul3 if cs['L']=='3' else Ul3p)@P[cs['P']]
    return W.T@np.stack([da,ds],1)          # Weyl Dirac matrix, charged-lepton mass basis; cols (atm, sol)
def uly_h(cs,Matm,Msol,conj=True):
    D=weyl_D(cs,Matm,Msol); return D.conj() if conj else D
def ordered(h,Matm,Msol):
    return (h,Matm,Msol) if Matm<=Msol else (h[:,::-1],Msol,Matm)
