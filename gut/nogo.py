"""SU(5) feasibility, step 2: the direct embedding of case VIII.
SU(5): 5bar = (d^c, L), 10 = (Q, u^c, e^c). Case VIII: L ~ 3' of weight 2 under the charged-lepton A5 (tau_l = omega);
e^c_i ~ singlets of weight k_i, so the 10_i inherit A5 singlet, weight k_i.
Residual symmetry at omega:  rho(ST) Y = (omega+1)^(-k) Y = (-omega^2)^(-k) Y.
 * Charged leptons (and down quarks, same term 5bar 10 Hbar): coupling 3' x 1_i needs Y_3'^(2+k_i)(omega), the ST eigenvector
   with eigenvalue (-omega^2)^-(2+k_i). Three independent rows need the three different eigenvalues: k_i/2 distinct mod 3.
 * Up quarks: 10_i 10_j H_5 (symmetric) and 10_i 10_j H_45 (antisymmetric) need an A5 singlet form of weight k_i+k_j,
   which is nonzero at omega only if k_i+k_j = 0 mod 6 (level-1 forms; E4(omega)=0, E6(omega)!=0).
We enumerate all weight assignments k_i in {0,2,...,16} with distinct residues, fill every allowed coupling with random
complex numbers (5 and 45 Higgs, independent Clebsches), and compute up-quark mass ratios and the CKM matrix."""
import sys, itertools, numpy as np
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','code')); from a5_cases import Ul
U0=Ul["3'"]; W,_,Z=np.linalg.svd(U0); V=W@Z; rng=np.random.default_rng(1)
res=[]
for ks in itertools.product(range(0,18,2),repeat=3):
    m=[(k//2)%3 for k in ks]
    if len(set(m))<3: continue
    # eigenvector of L-space attached to e^c_i: eigenvalue (-w^2)^-(2+k) -> index by ((2+k)/2) mod 3 ; columns of V are ST eigvecs
    # (ordering of V's columns vs eigenvalue is a fixed permutation; any assignment of distinct columns is equivalent here)
    for trial in range(20):
        y=rng.lognormal(size=3); y2=rng.lognormal(size=3)*np.exp(2j*np.pi*rng.random(3))
        col=[((2+k)//2)%3 for k in ks]
        Me=np.column_stack([y[i]*V[:,col[i]] for i in range(3)])                  # L x e^c
        Md=np.column_stack([y2[i]*V[:,col[i]] for i in range(3)]).T               # Q x d^c  (5bar 10: transpose, own Clebsch)
        Mu=np.zeros((3,3),complex)
        for i in range(3):
            for j in range(3):
                if (ks[i]+ks[j])%6==0:
                    s=rng.normal()+1j*rng.normal(); a=rng.normal()+1j*rng.normal()
                    Mu[i,j]+=s; Mu[j,i]+=0 if i==j else 0
        Mu=(Mu+Mu.T)/2                                                           # symmetric (5_H)
        A=np.zeros((3,3),complex)
        for i in range(3):
            for j in range(i+1,3):
                if (ks[i]+ks[j])%6==0: c=rng.normal()+1j*rng.normal(); A[i,j]=c; A[j,i]=-c   # antisymmetric (45_H)
        Mu=Mu+A
        su=np.sort(np.linalg.svd(Mu,compute_uv=False))
        Uu=np.linalg.eigh(Mu@Mu.conj().T)[1]; Ud=np.linalg.eigh(Md@Md.conj().T)[1]
        CKM=np.abs(Uu.conj().T@Ud); offd=np.sort((CKM-np.diag(np.diag(CKM))).ravel())[-1] if False else None
        # mixing beyond a permutation: largest |V| below 1 that is not ~0
        mix=max(min(x,np.sqrt(max(0,1-x**2))) for x in CKM.ravel())
        res.append((ks,su[0]/su[2],su[1]/su[2],mix))
r=np.array([[x[1],x[2],x[3]] for x in res])
print("assignments tested: %d (x20 random couplings)"%(len(res)//20))
print("rank of M_u (fraction with smallest singular value < 1e-12): %.2f"%np.mean(r[:,0]<1e-12))
print("median CKM mixing %.2e"%np.median(r[:,2])); print("largest CKM mixing |sin theta| found over all trials: %.2e"%r[:,2].max())
only5=[x for x in res]  # with 45_H the two non-zero blocks give non-degenerate masses; without it they are degenerate:
