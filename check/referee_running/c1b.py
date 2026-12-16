from c1 import *
import io,contextlib
print("\ncase delta  leading(Ue1*A12)  theta13 part(Ue3*A32)  approx -eps*s12c12 s13 sin2th23 cosd (m3+m2)/(m3-m2)")
sys_e=1e-3
for k in order:
    mm,_,_=lowmat(k); U,d=pmns(mm); P=np.diag([0,0,1.0]); T=U.conj().T@P@U
    def A(i,j):
        return -sys_e*T[i,j].real*(d[i]+d[j])/(d[j]-d[i]) + 1j*(-sys_e*T[i,j].imag*(d[j]-d[i])/(d[j]+d[i]))
    s13sq=abs(U[0,2])**2
    p1=2*np.real(np.conj(U[0,1])*U[0,0]*A(0,1))/(1-s13sq); p3=2*np.real(np.conj(U[0,1])*U[0,2]*A(2,1))/(1-s13sq)
    from a5_lepto import angles
    dl=angles(mm)[3]; s12,s13,s23=[np.sqrt(x) for x in myangles(mm)[:3]]
    ap=-sys_e*s12*np.sqrt(1-s12**2)*s13*np.sin(2*np.arcsin(s23))*np.cos(np.radians(dl))*(d[2]+d[1])/(d[2]-d[1])
    print("%-4s %5.1f  %.4f  %+.4f  %+.4f"%(k,dl,p1*1e3,p3*1e3,ap*1e3))
