"""Feasibility of 'the Joshitron is the inflaton' for case VIII, using the King-Wang modular hilltop rebuild (kw_inflation.py).
1. Inflaton (modulus) mass at tau = omega and the inflation scale, for the modified (H = 1 + alpha delta) best fit.
2. Reheating by Planck-suppressed modulus decay, Gamma = c^2 m^3 / (4 pi M_Pl^2) (c = O(1) model-dependent),
   T_RH = (90/(pi^2 g*))^(1/4) sqrt(Gamma M_Pl)  [reduced M_Pl].
3. Compare with case VIII's needs: thermal leptogenesis T_RH >= 1.4e10 GeV (inflaton/hot_trh_sm_output.txt);
   inflaton-fed T_RH >= T_min(M1)/BR with T_min from inflaton/nonthermal_output.txt (eta_B linear in BR x T_RH there).
4. N* for this potential with inflation ending at x_e ~ 0.4 (their waterfall), and the resulting n_s."""
import numpy as np
from kw_inflation import run, derivs
MPL=2.435e18; LNK=np.log(0.05/(67.4/299792.458))
res=run(3.636,-2.73e-3,55); m=res['m_omega_GeV']
print("modified King-Wang best fit (N=55): n_s %.4f, r %.1e, Lambda_V %.1e M_Pl, H_inf %.1e GeV, inflaton mass at omega %.2e GeV"%(res['ns'],res['r'],res['LambdaV'],res['H_inf_GeV'],m))
for c in (0.3,1,3):
    G=c**2*m**3/(4*np.pi*MPL**2); T=(90/(np.pi**2*106.75))**0.25*np.sqrt(G*MPL)
    print("  c=%-3g  Gamma %.1e GeV  T_RH %.1e GeV"%(c,G,T))
Tmin={'SM':{3e11:2.41e8,1e12:7.24e7},'MSSM':{3e11:1.22e8,1e12:3.66e7}}
G=m**3/(4*np.pi*MPL**2); T1=(90/(np.pi**2*106.75))**0.25*np.sqrt(G*MPL)
print("thermal leptogenesis needs T_RH >= 1.4e10 GeV: %s for c = 1"%('OK' if T1>=1.4e10 else 'NO'))
print("kinematics: M1 < m/2 = %.1e GeV"%(m/2))
for th,d in Tmin.items():
    for M1,T in d.items():
        if M1<m/2: print("  %-4s M1 = %.0e GeV: inflaton-fed needs BR(phi -> N1 N1) >= %.2f at c = 1 (>= %.2f at c = 3)"%(th,M1,T/T1,T/(3*T1)))
# N* with x_e = 0.4 and this T_RH
A,al=3.636,-2.73e-3; L4=res['LambdaV']**4
ve=derivs(0.4,A,al)[0]*L4*1.5
for N in (50,52,55):
    vs=derivs(res['x_star'],A,al)[0]*L4
print("rho_end^1/4 = %.1e GeV"%((ve)**0.25*MPL))
def Nstar(T,g=106.75):
    N=55.
    for _ in range(30):
        r_=run(A,al,N); Vs=24*np.pi**2*(r_['r']/16)*2.1e-9; rend=ve; rth=min(np.pi**2/30*g*(T/MPL)**4,rend)
        Nn=67-LNK+0.25*np.log(Vs**2/rend)+np.log(rth/rend)/12-np.log(g)/12
        if abs(Nn-N)<0.05: break
        N=Nn
    return Nn,run(A,al,Nn)
for T in (T1,1e9):
    N,r_=Nstar(T); print("T_RH %.1e: N* = %.1f -> n_s %.4f, r %.1e"%(T,N,r_['ns'],r_['r']))
