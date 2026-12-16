"""Numerical A5 weight-2 triplet modular forms of Gamma(5), built from log-derivatives of Siegel functions,
projected onto the 3 and 3' irreps with the paper's rho(S), rho(T) by solving the intertwiner equations."""
from a5grp import *
NMAX=400
def D(a1,a2,tau):
    q=np.exp(2j*pi*tau); qz=np.exp(2j*pi*(a1*tau+a2)); n=np.arange(0,NMAX)
    B2=a1*a1-a1+1/6
    t1=(n+a1)*q**n*qz/(1-q**n*qz)
    if a1==0: t1[0]=0.0
    n1=n[1:]
    t2=(n1-a1)*q**n1/qz/(1-q**n1/qz)
    return B2/2-np.sum(t1)-np.sum(t2)
labels=[]
for a1 in range(5):
    for a2 in range(5):
        if (a1,a2)==(0,0): continue
        m=((-a1)%5,(-a2)%5)
        if m in labels: continue
        labels.append((a1,a2))
def fvals(tau): return np.array([D(a1/5,a2/5,tau) for a1,a2 in labels])
rng=np.random.default_rng(1)
pts=[complex(x,y) for x,y in zip(rng.uniform(-0.5,0.5,40),rng.uniform(0.9,1.6,40))]
F=np.array([fvals(t) for t in pts]).T   # 12 x 40
U,s,Vh=np.linalg.svd(F,full_matrices=False); print("singular values",np.round(s/s[0],8))
r=np.sum(s/s[0]>1e-9); B=U[:,:r].conj().T  # basis combos (r x 12)
print("dim weight-2 space =",r)
def basis_vals(tau): return B@fvals(tau)
def action(gam):
    (a,b),(c,d)=gam
    X=np.array([basis_vals(t) for t in pts]).T
    Xg=np.array([(c*t+d)**-2*basis_vals((a*t+b)/(c*t+d)) for t in pts]).T
    A,res,_,_=np.linalg.lstsq(X.T,Xg.T,rcond=None)   # Xg = A^T X
    A=A.T; print("  action fit residual %.1e"%np.max(abs(A@X-Xg)))
    return A
AS=action([[0,-1],[1,0]]); AT=action([[1,1],[0,1]])
def intertwine(rS,rT):
    # C A = rho C ; unknown C (3 x r): vec
    n=3*r; rows=[]
    for A,R in ((AS,rS),(AT,rT)):
        # (C A)_{ij} - (R C)_{ij} = sum_k C_ik A_kj - sum_k R_ik C_kj
        M=np.zeros((3*r,3*r),complex)
        for i in range(3):
            for j in range(r):
                row=i*r+j
                for k in range(r): M[row,i*r+k]+=A[k,j]
                for k in range(3): M[row,k*r+j]-=R[i,k]
        rows.append(M)
    M=np.vstack(rows); u,s,vh=np.linalg.svd(M); print("  smallest sv",np.round(s[-3:],8))
    return vh[-1].conj().reshape(3,r)
Y2p_i=np.array([1,-0.558,-0.316])
S3p=[S for S in find3p() if np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)][0]
for name,rS,rT in (("3",S3,T3),("3'",S3p,T3p)):
    print("rep",name); C=intertwine(rS,rT)
    Y=lambda t: C@basis_vals(t)
    yi=Y(1j); print("  Y(i) =",show(yi), " rho(S)Y+Y resid %.1e"%np.max(abs(rS@yi+yi)/abs(yi[0])))
    for t,lab in ((0.7+0.1j,"7/10+i/10"),(4+1j,"4+i"),(1j+1,"1+i"),(3+1j,"3+i"),(2+1j,"2+i")):
        print("  Y(%s) ="%lab,show(Y(t)))
    # q-expansion check: Y2/Y1 ~ q^{1/5} at large Im
    t=0.1+3j; y=Y(t); q=np.exp(2j*pi*t); print("  large-Im behaviour: |Y2/Y1|/|q|^(p) for p=1/5,2/5:",abs(y[1]/y[0])/abs(q)**0.2,abs(y[1]/y[0])/abs(q)**0.4)
