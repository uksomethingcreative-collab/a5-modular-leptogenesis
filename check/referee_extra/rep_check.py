from a5grp import *
import sys
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from a5_cases import Ul
Y2p_i=np.array([1,-0.558,-0.316]); 
for S in find3p():
    ok1=np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)
    D=Ul["3'"].conj().T@(S@T3p)@Ul["3'"]
    print("3' S cand: S Y'(i)=-Y'(i)?",ok1," Ul' diagonalises ST? offdiag max %.3f"%np.max(abs(D-np.diag(np.diag(D)))))
S3p=[S for S in find3p() if np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)][0]
D=Ul['3'].conj().T@(S3@T3)@Ul['3']; print("Ul3 diagonalises ST: offdiag %.4f"%np.max(abs(D-np.diag(np.diag(D)))))
# weight-4 at tau=i, rep 3: rho(S) eigenvalue +1 (unique)
wv,vv=np.linalg.eigh(S3); print("eig S3",np.round(wv,3))
Y4i=vv[:,np.argmax(wv)]; Y4i=Y4i/Y4i[0]; print("Y3(4)(i) =",show(Y4i), " exact (1-sqrt5)/(2sqrt2)=%.4f"%((1-s5)/(2*r2)))
# weight-2 at i, rep 3: -1 eigenspace (2-dim); paper value (1,2.140,0.148)
Y2i=np.array([1,2.140,0.148]); print("S3 Y2i + Y2i residual",np.round(S3@Y2i+Y2i,4))
# case I: tau_atm = 7/10+i/10 = gamma(i), gamma=[[1,2],[1,3]]
gam=[[1,2],[1,3]]; ti=(1j*1+2)/(1j+3); print("gamma(i)=",ti)
R=rho(gam,S3,T3)
print("case I weight 4: rho(gam) Y3(4)(i):",show(R@Y4i))
print("case I weight 2: rho(gam) Y3(2)(i):",show(R@Y2i))
print("paper (-3+11i)/(13 sqrt2) =",show([1,(-3+11j)/(13*r2)]))
# all gammas with gamma(i)=tau (gamma*S also): check
print("with gamma S:",show(rho(np.array(gam)@SL2S,S3,T3)@Y4i))
# eigen check: stabiliser of tau_I is gam S gam^-1 ; weight-4 eigenvalue +1 unique?
Rst=R@S3@np.linalg.inv(R); wv=np.linalg.eigvals(Rst); print("stabiliser eigvals",np.round(wv,3))
# case I tau_sol = 5/2 + i sqrt3/2 : orbit of omega; check Ys=(1,0.239,-2.090) is weight-4 eigvec
# omega = -1/2+i sqrt3/2 ; tau_sol = T^3 omega ; stabiliser of omega is ST (order 3)
for k in [2,4]:
    St=S3@T3  # ST fixes omega? ST(omega)=S(omega+1)= -1/(omega+1) = omega. yes
    # Y(omega) = (c omega + d)^k rho(ST) Y(omega); ST=[[0,-1],[1,1]] -> c omega+d = omega+1
    lam=(np.exp(2j*pi/3)+1)**(-k)
    wv,vv=np.linalg.eig(St); j=np.argmin(abs(wv-lam)); Yw=vv[:,j]
    print("weight",k,"Y3 at omega:",show(Yw),"; tau_sol=omega+3 -> T^3:",show(np.linalg.matrix_power(T3,3)@Yw))
print("paper case I Ys:",show([1,0.239,-2.090]))
# V: Ya (3,wt2) = (1,0.148e^{4pi i/5},2.140e^{-4pi i/5}) - T^n Y2i ? 
for n in range(5): print("T^%d Y3(2)(i)"%n,show(np.linalg.matrix_power(T3,n)@Y2i))
for n in range(5): print("T^%d Y3'(2)(i)"%n,show(np.linalg.matrix_power(T3p,n)@Y2p_i))
# weight 4 3' at omega
for k in [4]:
    lam=(np.exp(2j*pi/3)+1)**(-k); wv,vv=np.linalg.eig(S3p@T3p); j=np.argmin(abs(wv-lam)); Yw=vv[:,j]
    for n in range(5): print("3' wt4 T^%d Y(omega):"%n,show(np.linalg.matrix_power(T3p,n)@Yw))
    lam=(np.exp(2j*pi/3)+1)**(-k); wv,vv=np.linalg.eig(S3@T3); j=np.argmin(abs(wv-lam)); Yw=vv[:,j]
    for n in range(5): print("3 wt4 T^%d Y(omega):"%n,show(np.linalg.matrix_power(T3,n)@Yw))
