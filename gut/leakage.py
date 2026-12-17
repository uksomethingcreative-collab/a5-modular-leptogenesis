"""SU(5) feasibility, step 3: if the quark sector gets extra structure (e.g. its own modulus), SU(5) ties the left-handed
down-quark rotation to the right-handed charged-lepton rotation (10 = Q + e^c). A right-handed lepton rotation theta_R feeds the
left-handed one only as theta_L ~ theta_R * m_i/m_j (hierarchical charged leptons). We apply such left rotations to case VIII
and record the shifts in its predictions.
 Scenario A: theta_R = CKM-sized (0.227, 0.042, 0.0037), GUT-scale ratios m_e/m_mu = 1/207, m_mu/m_tau = 1/17 (MSSM-ish ~1/17).
 Scenario B: theta_R = O(1) (maximal), the worst case: theta_L = m_i/m_j.
Phases random. 2000 draws each."""
import sys, numpy as np
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','code')); from a5_cases import cases, mnu; from a5_lepto import basis, angles
c=cases['VIII']; sc,perm,conj,B,_=basis(c); m,_,_=mnu(c,False); mm0=B@m@B.T; mm0=mm0.conj() if conj else mm0
s0=angles(mm0); rng=np.random.default_rng(3)
def R(t12,t23,t13,ph):
    def r(i,j,t,p):
        M=np.eye(3,dtype=complex); M[i,i]=M[j,j]=np.cos(t); M[i,j]=np.sin(t)*np.exp(-1j*p); M[j,i]=-np.sin(t)*np.exp(1j*p); return M
    return r(1,2,t23,ph[0])@r(0,2,t13,ph[1])@r(0,1,t12,ph[2])
print("case VIII unperturbed: s12 %.4f s23 %.4f delta %.1f"%(s0[0],s0[2],s0[3]%360))
for name,(a12,a23,a13) in {'A: CKM-sized right-handed rotations':(0.227/207,0.042/17,0.0037/3500),
                           'B: maximal right-handed rotations (worst case)':(1/207,1/17,1/3500)}.items():
    d12=[];d23=[];dd=[]
    for _ in range(2000):
        Rt=R(a12,a23,a13,2*np.pi*rng.random(3)); mm=Rt.conj().T@mm0@Rt.conj()
        s=angles(mm); d12.append(s[0]-s0[0]); d23.append(s[2]-s0[2]); dd.append((s[3]-s0[3]+180)%360-180)
    print("%-48s max |shift|: s12 %.4f  s23 %.4f  delta %.1f deg"%(name,np.max(np.abs(d12)),np.max(np.abs(d23)),np.max(np.abs(dd))))
print("for comparison, case VIII's own prediction window (Delta chi2<=9): s12 0.3044-0.3068, s23 0.569-0.585, delta 215-217 deg")
