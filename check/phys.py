from model import *
from fitperm import pm
Cg=np.array([[1,0,0],[0,0,1],[0,1,0]])
def Mphys(cs):  # Weyl light mass matrix in flavour (modular) basis with CG contraction L1Y1+L2Y3+L3Y2
    a=Cg@cs['Ya']; s=Cg@cs['Ys']
    return cs['ma']*np.outer(a,a)+cs['ma']*cs['r']*np.exp(1j*pi*cs['eta'])*np.outer(s,s)
if __name__=='__main__':
  for k,cs in cases.items():
    M=Mphys(cs); U0=(Ul3 if cs['L']=='3' else Ul3p)
    UB,d=takagi(M)
    for pn,Pm in P.items():
        U=(U0@Pm).conj().T@UB
        o=pm(U)
        if abs(o[0]-0.305)<0.01 and abs(o[1]-cs['tab'][1])<0.002:
            print(k,pn,np.round(o,4),'paperP',cs['P'],'paper',cs['tab'][:5])
