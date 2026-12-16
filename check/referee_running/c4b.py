from common import *
from a5_lepto import h_matrix
print("Yukawa-nu one-loop term dm = eps*(X^T m + m X), eps such that the tau-equivalent eps=0.0485 scale applied to X normalised to max eig 1")
for kk in order:
    c=allc[kk]; sc,perm,conj,B,_=basis(c); mm,_,_=lowmat(kk)
    ca,cs=h_matrix(c,B,conj,1e12,1e12); h=np.column_stack([ca,cs])
    # check h reproduces mm direction: m ~ h h^T (up to sign/scale)
    mh=h@h.T; r=np.abs(np.trace(mh.conj().T@mm))/np.linalg.norm(mh)/np.linalg.norm(mm)
    s0=myangles(mm)
    out=[]
    for X in [h.conj()@h.T, h@h.conj().T]:
        X=X/np.linalg.eigvalsh(X@X.conj().T).max()**0.5
        e=0.0485; m2=mm-e*(X.T@mm+mm@X)
        a=myangles(m2); out.append((a[0]-s0[0],a[1]-s0[1],a[4][0]))
    print("%-4s overlap(m,hh^T)=%.4f | X=h*h^T: ds12 %+.5f ds13 %+.5f m1 %.1e | X=hh^dag: ds12 %+.5f ds13 %+.5f m1 %.1e"%(kk,r,*out[0],*out[1]))
