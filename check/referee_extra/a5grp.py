import numpy as np, itertools
pi=np.pi; s5=np.sqrt(5); r2=np.sqrt(2); g=(1+s5)/2; w=np.exp(2j*pi/5)
e=lambda x: np.exp(1j*pi*x)
S3=np.array([[1,-r2,-r2],[-r2,-g,1/g],[-r2,1/g,-g]])/s5
T3=np.diag([1,w,w**4]).astype(complex)
# 3': find S with S^2=1, (ST)^3=1, T=diag(1,w^2,w^3)
T3p=np.diag([1,w**2,w**3]).astype(complex)
def find3p():
    out=[]
    vals=[g,-g,1/g,-1/g]
    for d0 in [1,-1]:
      for s in itertools.product([1,-1],repeat=2):
        for a,b,c in itertools.product(vals,repeat=3):
          S=np.array([[d0,s[0]*r2,s[1]*r2],[s[0]*r2,a,b],[s[1]*r2,b,c]])/s5
          if np.allclose(S@S,np.eye(3)) and np.allclose(np.linalg.matrix_power(S@T3p,3),np.eye(3)): out.append(S)
    return out
SL2S=np.array([[0,-1],[1,0]]); SL2T=np.array([[1,1],[0,1]])
def word(gam):
    """decompose gam in SL2Z into list of ('S',) and ('T',n) with product = +-gam"""
    M=np.array(gam,dtype=int); W=[]
    # reduce: find word w such that w^{-1} applied... use standard: while c!=0
    ops=[]
    while M[1,0]!=0:
        a,c=M[0,0],M[1,0]
        n=int(np.floor(a/c)) if c!=0 else 0
        # M -> T^{-n} M
        M=np.array([[1,-n],[0,1]])@M; ops.append(('T',n))
        M=np.array([[0,1],[-1,0]])@M; ops.append(('S',))   # S^{-1} M
    # now M upper triangular +-[[1,b],[0,1]]
    b=M[0,1]*M[0,0]; ops.append(('T',int(b)))
    return ops, M[0,0]
def rho(gam,S,T):
    ops,sgn=word(gam); R=np.eye(3,dtype=complex)
    for o in ops:
        R=R@(S if o[0]=='S' else np.linalg.matrix_power(T,o[1]) if o[1]>=0 else np.linalg.matrix_power(T.conj(),-o[1]))
    # check matrix
    Mt=np.eye(2,dtype=int)
    for o in ops: Mt=Mt@(SL2S if o[0]=='S' else np.linalg.matrix_power(SL2T,o[1]) if o[1]>=0 else np.linalg.matrix_power(np.array([[1,-1],[0,1]]),-o[1]))
    assert np.allclose(abs(Mt),abs(np.array(gam))) and (np.allclose(Mt,gam) or np.allclose(Mt,-np.array(gam))), (Mt,gam)
    return R
def show(v): v=np.array(v)/v[0]; return ' '.join(f"{abs(x):.4f}e^{np.angle(x)/pi:+.4f}πi" for x in v)
