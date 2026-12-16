import numpy as np
pi=np.pi
def e(x): return np.exp(1j*pi*x)
s5=np.sqrt(5)
# Eq 5.12 exact, L~3, gamma_l = ST
a=2*np.sqrt(75+30*s5); b=2*np.sqrt(75-15*s5); c=np.sqrt(75+30*s5)
Ul3=np.array([[a*e(4/5), b*e(4/5), b*e(-1/5)],
              [b*e(-2/5),(15+c)*e(3/5),(15-c)*e(3/5)],
              [b, 15-c, 15+c]])/30
# Eq 5.13 numeric, L~3'
Ul3p=np.array([[0.695*e(-2/5),0.695*e(3/5),0.188*e(-2/5)],
               [0.594*e(1/5),0.406*e(1/5),0.695*e(-4/5)],
               [0.406,0.594,0.695]])
P={'123':np.eye(3),'231':np.array([[0,1,0],[0,0,1],[1,0,0]]),'321':np.array([[0,0,1],[0,1,0],[1,0,0]]),
   '312':np.array([[0,0,1],[1,0,0],[0,1,0]]),'132':np.array([[1,0,0],[0,0,1],[0,1,0]]),'213':np.array([[0,1,0],[1,0,0],[0,0,1]])}
V=lambda *z: np.array(z,dtype=complex)
cases={
 'II':  dict(L='3', P='231', Ya=V(1,0.148*e(-4/5),2.140*e(4/5)), Ys=V(1,1.144*e(4/5),1.144*e(-4/5)), ma=7.596,r=0.609,eta=1.313,
             tab=(0.305,0.02233,0.485,1.019,0.318,8.589,50.314,3.213)),
 'III': dict(L='3', P='231', Ya=V(1,0.685*e(2/5),1.560*e(3/5)), Ys=V(1,-0.437,-0.437), ma=11.223,r=1.047,eta=1.331,
             tab=(0.305,0.02233,0.512,1.155,1.895,8.576,50.324,3.521)),
 'VII': dict(L='3', P='312', Ya=V(1,1.560*e(-3/5),0.685*e(-2/5)), Ys=V(1,-0.437,-0.437), ma=11.219,r=1.050,eta=0.670,
             tab=(0.305,0.02231,0.487,1.844,0.104,8.596,50.309,3.521)),
 'VIII':dict(L="3'",P='321', Ya=V(1,-0.558,-0.316), Ys=V(1,0.855*e(-3/5),0.585*e(-2/5)), ma=37.369,r=0.230,eta=0.328,
             tab=(0.305,0.02244,0.575,1.197,1.460,8.571,50.327,3.602)),
 'IX':  dict(L='3', P='321', Ya=V(1,0.685*e(2/5),1.560*e(3/5)), Ys=V(1,-0.437,-0.437), ma=10.899,r=1.113,eta=1.686,
             tab=(0.305,0.02222,0.514,1.981,1.683,8.597,50.308,3.215)),
}
def Ulfull(cs): return (Ul3 if cs['L']=='3' else Ul3p)@P[cs['P']]
def takagi(M):
    """return U, d with U^T M U = diag(d) real>=0 ascending"""
    H=M.conj().T@M
    w,W=np.linalg.eigh(H)
    D=W.T@M@W
    ph=np.exp(-1j*np.angle(np.diag(D))/2)
    U=W*ph
    return U, np.real(np.diag(U.T@M@U))
def std_params(U):
    """extract PDG angles/delta from U where U = Q * PDG(δ) * diag(e^{iα/2},e^{iβ/2},1)"""
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2)
    s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    c12=np.sqrt(1-s12**2); c23=np.sqrt(1-s23**2)
    # Jarlskog invariant from rephasing-invariant combos
    J=np.imag(U[0,0]*U[1,1]*np.conj(U[0,1])*np.conj(U[1,0]))
    # PDG: J = s12c12 s23c23 s13 c13^2 sin(δ)
    # cos δ from |U_mu1|^2
    cd=(abs(U[1,0])**2 - (s12*c23)**2 - (c12*s23*s13)**2)/(2*s12*c23*c12*s23*s13)
    sd=J/(s12*c12*s23*c23*s13*c13**2)
    d=np.arctan2(sd,np.clip(cd,-1,1))%(2*pi)
    return s12**2,s13**2,s23**2,d,J
def majorana_beta(U):
    # rephase rows to PDG form: U_e1, U_e2/e^{iβ/2}... compute β via invariant arg(U_e2^2 * conj(U_e3^2)) = β - (-2δ)...
    pass
def Mnu_flav(cs, sign_eta=1):
    return cs['ma']*np.outer(cs['Ya'],cs['Ya'])+cs['ma']*cs['r']*np.exp(1j*pi*cs['eta']*sign_eta)*np.outer(cs['Ys'],cs['Ys'])
