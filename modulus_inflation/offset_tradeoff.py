"""Trade-off if the modulus vacuum sits a distance |u0| from omega (u = (tau-omega)/(tau-omega-bar)).
(a) VIII's predictions: near omega the charged-lepton forms acquire components along the other ST eigenvectors at O(u) and O(u^2)
    (residual-charge differences 1 and 2), so U_l is rotated by angles ~ a1 |u0| and ~ a2 |u0|^2 with O(1) coefficients.
    We draw a1, a2 log-uniform in [0.3, 3] and random phases, apply the rotation to case VIII and record the shift in delta, s23.
(b) Reheating: every neutral-pair coupling of the canonical modulus is proportional to the offset (canonical displacement
    ~ sqrt(3/2)|delta tau|/Im tau = sqrt(3/2)*sqrt(3)|u0|/(sqrt(3)/2) = sqrt(6)|u0| in Planck units), so T_RH scales as sqrt(6)|u0|
    times the unsuppressed estimate (3.5e8 GeV at c = 1, modulus_inflation/feasibility_output.txt). Case VIII inflaton-fed needs
    T_RH >= 3.7e7/BR (MSSM, M1 = 1e12 GeV) or 7.2e7/BR (SM)."""
import sys, os, numpy as np
sys.path.insert(0,'../code'); sys.path.insert(0,'../gut')
from a5_cases import cases, mnu; from a5_lepto import basis, angles
from leakage import R
c=cases['VIII']; sc,perm,conj,B,_=basis(c); m,_,_=mnu(c,False); mm0=B@m@B.T; mm0=mm0.conj() if conj else mm0
s0=angles(mm0); rng=np.random.default_rng(5)
print("u0      max|d delta| (median)    max|d s23| (median)    T_RH (c=1)   needs BR >= (MSSM / SM)")
for u0 in (0.001,0.003,0.01,0.03,0.1,0.3):
    dd=[];d23=[]
    for _ in range(1500):
        a1,a2=np.exp(rng.uniform(np.log(0.3),np.log(3),2)); pairs=rng.permutation(3)
        t=[0,0,0]; t[pairs[0]]=a1*u0; t[pairs[1]]=a2*u0**2
        Rt=R(t[0],t[1],t[2],2*np.pi*rng.random(3)); mm=Rt.conj().T@mm0@Rt.conj(); s=angles(mm)
        dd.append(abs((s[3]-s0[3]+180)%360-180)); d23.append(abs(s[2]-s0[2]))
    T=3.5e8*np.sqrt(6)*u0
    print("%-7g %6.1f deg (%5.2f)      %.4f (%.4f)      %.1e     %s / %s"%(u0,np.max(dd),np.median(dd),np.max(d23),np.median(d23),T,
          ('%.2f'%(3.7e7/T) if 3.7e7/T<=1 else 'impossible'),('%.2f'%(7.2e7/T) if 7.2e7/T<=1 else 'impossible')))
print("case VIII window (Delta chi2 <= 9): delta 215-217 deg (+-1), s23 0.569-0.585 (+-0.008)")
