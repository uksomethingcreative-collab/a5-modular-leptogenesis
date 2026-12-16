import numpy as np
from a5_cases import cases, Ul, mnu
from a5_mix import angles
def B_of(c,swap=False):
    perm=[int(x)-1 for x in c['P']]
    B=np.eye(3)[perm]@Ul[c['L']].conj().T
    if swap: B=np.eye(3)[[0,2,1]]@B
    return B
if __name__=="__main__":
  for k,c in cases.items():
    m,Ya,Ys=mnu(c,False)
    for swap in [False,True]:
        B=B_of(c,swap); s12,s13,s23,d,U=angles(B@m@B.T)
        print(k,"paperP" if not swap else "mu<->tau","s12 %.4f s13 %.5f s23 %.3f d %.1f | |col1| %s"%(s12,s13,s23,d,np.round(abs(U[:,0]),3)), "| paper s23 %.3f d %.1f"%(c['pred']['s23'],c['pred']['d']*180))
