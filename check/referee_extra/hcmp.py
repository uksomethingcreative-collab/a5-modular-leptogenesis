import numpy as np, sys
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from recon import *
from a5_lepto import basis, h_matrix
v=174.0
def my_h(c,Ma,Ms):
    W=Ul[c['L']]@Pm[c['P']]
    da=1j*np.sqrt(c['ma']*1e-12*Ma)/v*(C@np.array(c['Ya'],complex))
    ds=1j*e(c['eta']/2)*np.sqrt(c['ma']*c['r']*1e-12*Ms)/v*(C@np.array(c['Ys'],complex))
    return (W.T@np.stack([da,ds],1)).conj()      # ULYSSES h = Y_Weyl^*, columns (atm, sol)
def inv(h):
    hh=h.conj().T@h
    return hh, np.array([np.imag(np.conj(h[a,0])*h[a,1]*hh[0,1]) for a in range(3)])
if __name__=="__main__":
  for k,c in cases_extra.items():
    sc,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,1e11,3e11); ht=np.stack([ca,cs],1)
    hm=my_h(c,1e11,3e11)
    a,b=inv(ht),inv(hm)
    print(k,"team perm",perm,"conj",conj,"| h^dag h rel diff %.1e"%(np.max(abs(a[0]-b[0]))/np.max(abs(b[0]))),
          "| flavour CP inv team",np.array2string(a[1]/np.max(abs(b[1])),precision=4)," mine",np.array2string(b[1]/np.max(abs(b[1])),precision=4),
          "| |h_a,i| team",np.round(abs(ht).ravel()*1e3,3)," mine",np.round(abs(hm).ravel()*1e3,3))
    # also light-mass check in ULYSSES convention: m=-v^2 h M^-1 h^T ; angles of conj (ULYSSES U d U^T) => delta
    m=-v**2*hm@np.diag([1/1e11,1/3e11])@hm.T*1e12
    U,d=takagi(m.conj()); print("   ULYSSES-convention m: from my h: delta/pi(PDG of m*) %.4f , masses"%params(U)[3],np.round(d,3))
