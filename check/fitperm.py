from model import *
def pm(U):
    s12,s13,s23,dl,J=std_params(U)
    beta=(2*np.angle(U[0,1]*np.conj(U[0,2]))-2*dl)%(2*pi)
    return np.array([s12,s13,s23,dl/pi,beta/pi])
for k,cs in cases.items():
    M=Mnu_flav(cs); U0=(Ul3 if cs['L']=='3' else Ul3p)
    UA,_=takagi(M.conj())   # M = UA d UA^T
    UB,_=takagi(M)          # UB^T M UB = d
    for pn,Pm in P.items():
        for lab,U in [('A:Ul^+ UA',(U0@Pm).conj().T@UA),('B:Ul^+ UB',(U0@Pm).conj().T@UB),('C:Ul^T UB',(U0@Pm).T@UB)]:
            o=pm(U)
            if abs(o[0]-0.305)<0.01 and abs(o[1]-cs['tab'][1])<0.002:
                print(k,pn,lab,np.round(o,4),' paper',cs['P'],cs['tab'][:5])
