"""Cross-check of the hand-written one-loop betas in king2018_running.py against PyR@TE 3 (Sartore & Schienbein,
arXiv:2007.12700), which derives them automatically from the model file check/pyrate/SMnuR.model
(SM + 2 right-handed neutrinos with a Majorana mass). PyR@TE's generated betas: check/pyrate/RGEs.py.
Convention map (PyR@TE is left-right; our code is right-left with Ynu = lam^T):
  lam_ours = conj(Ynu_py), M_ours = conj(MN_py), Ye_ours = Ye_py^+, lambda_H(ours) = 4 lambda_py.
The Weinberg-operator running (kappa) is not renormalisable, so PyR@TE cannot produce it; those coefficients
are taken from Antusch et al. (hep-ph/0108005, hep-ph/0203233) as REAP does."""
import sys, os, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,os.path.join(H,'..','check','pyrate'))
import RGEs as P
import king2018_running as R
rng=np.random.default_rng(1); worst=0
for trial in range(20):
    c=lambda *s:(rng.normal(size=s)+1j*rng.normal(size=s))*0.3
    Ynu=np.matrix(c(3,2)); MN=c(2,2); MN=np.matrix(MN+MN.T); Ye=np.matrix(c(3,3)*0.2)
    yt,yc,yb=rng.uniform(0.3,1.0),rng.uniform(0,.01),rng.uniform(0,.05)
    Yu=np.matrix(np.diag([0,yc,yt]).astype(complex)); Yd=np.matrix(np.diag([0,0,yb]).astype(complex))
    g1,g2,g3=rng.uniform(.3,.7,3); lpy=rng.uniform(-.1,.3)
    ref=dict(g=[P.beta_g1(1,g1),P.beta_g2(1,g2),P.beta_g3(1,g3)],
             Yu=np.diag(P.beta_Yu(1,g1,g2,g3,Yu,Yd,Ye,Ynu)),Yd=np.diag(P.beta_Yd(1,g1,g2,g3,Yu,Yd,Ye,Ynu)),
             Ye=np.array(P.beta_Ye(1,g1,g2,Yu,Yd,Ye,Ynu)),Ynu=np.array(P.beta_Ynu(1,g1,g2,Yu,Yd,Ye,Ynu)),
             MN=np.array(P.beta_MN(1,Ynu,MN)),lam=P.beta_lambda_(1,g1,g2,Yu,Yd,Ye,Ynu,lpy))
    y=R.pack([g1,g2,g3],np.array([yt,yc]),np.array([yb]),np.array(Ye.H),4*lpy,np.array(Ynu).conj(),np.array(MN).conj(),np.zeros((3,3),complex))
    g,dYu,dYd,dYe,dlH,dlam,dM,_=R.unpack(R.rhs(0,y,2)*R.P16,2)
    diffs=[np.max(np.abs(np.array(ref['g'])-g)),abs(ref['Yu'][2]-dYu[0]),abs(ref['Yu'][1]-dYu[1]),abs(ref['Yd'][2]-dYd[0]),
           np.max(np.abs(ref['Ye'].conj().T-dYe)),np.max(np.abs(ref['Ynu'].conj()-dlam)),np.max(np.abs(ref['MN'].conj()-dM)),
           abs(4*complex(ref['lam']).real-dlH)]
    worst=max(worst,max(diffs))
names="gauge, y_t, y_c, y_b, Ye, Ynu, M, lambda_H"
print(f"max |ours - PyR@TE| over 20 random complex points, all betas ({names}): {worst:.2e}")
