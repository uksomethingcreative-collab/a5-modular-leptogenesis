from common import *
pi=np.pi
def run(m,eps): J=np.diag([1,1,np.exp(-eps)]); return J@m@J
def pmns(m):
    H=m@m.conj().T; w,U=np.linalg.eigh(H); idx=np.argsort(w); U=U[:,idx]
    # make D real positive: m = U D U^T -> fix phases
    D=U.conj().T@m@U.conj(); ph=np.exp(1j*np.angle(np.diag(D))/2); U=U*ph  # U-> U diag(ph)
    D=U.conj().T@m@U.conj()
    return U,np.real(np.diag(D))
def analytic_first_order(m,eps):
    # exact first-order perturbation: dm = -eps (P m + m P), P=diag(0,0,1)
    U,d=pmns(m); P=np.diag([0,0,1.0]); T=U.conj().T@P@U
    A=np.zeros((3,3),complex)
    for i in range(3):
        for j in range(3):
            if i==j: continue
            re=-eps*T[i,j].real*(d[i]+d[j])/(d[j]-d[i]); im=-eps*T[i,j].imag*(d[j]-d[i])/(d[j]+d[i])
            A[i,j]=re+1j*im
    dU=U@A
    s13sq=abs(U[0,2])**2; ds13sq=2*np.real(np.conj(U[0,2])*dU[0,2])
    # s12^2 = |U_e2|^2/(1-|U_e3|^2)
    de2=2*np.real(np.conj(U[0,1])*dU[0,1])
    ds12=de2/(1-s13sq)+abs(U[0,1])**2*ds13sq/(1-s13sq)**2
    return ds12
def antusch_leading(m,eps):
    s12,s13,s23,_,ms=myangles(m)
    F=ms[1]**2/(ms[1]**2-ms[0]**2)
    th=np.arcsin(np.sqrt(s12)); dth=(eps/2)*np.sin(2*th)*s23*F
    return np.sin(2*th)*dth
print("case | numeric ds12 at eps=1e-3 (x1000) | first-order full | Antusch Eq.8 leading (x1000) | numeric at eps=0.0485 | ratio num/leading")
for k in order:
    mm,_,_=lowmat(k); s0=myangles(mm)[0]
    e=1e-3; num=myangles(run(mm,e))[0]-s0
    fo=analytic_first_order(mm,e); al=antusch_leading(mm,e)
    big=myangles(run(mm,0.0485))[0]-s0
    print("%-4s %.5f  %.5f  %.5f  | %.4f  | %.2f"%(k,num*1e3/1e3*1000/1,fo*1000,al*1000,big,num/al))
