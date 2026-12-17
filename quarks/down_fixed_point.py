"""One round on quark mixing. Pati-Salam: Q shares L's A5 triplet, so the up-quark left rotation V_uL is fixed by the Dirac columns
(mapping A: top <-> Y_atm, charm <-> Y_sol). Hypothesis: the down quarks get their own modulus tau_d at a fixed point.
Residual symmetry then forces every down column to be an eigenvector of the stabiliser element g of tau_d.
(i) STRICT: b and s at the same fixed point -> V_dL = eigenbasis of g (order 3 or 5; order 2 leaves a 2D degeneracy, treated in (ii)).
    Candidates: all A5 elements of order 3 and 5 (all fixed points mod Gamma(5)), every assignment of eigenvectors to (d,s,b).
(ii) LOOSE: b and s columns each any non-degenerate fixed-point eigen-direction (any element), or the Dirac directions themselves.
CKM = V_uL^dagger V_dL, independent of the charged-lepton modulus. GUT-scale Yukawas from 2510.01312 (SM, 1e16 GeV)."""
import sys, os, numpy as np, itertools
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code'))
from a5_cases import cases; from a5_cases_extra import cases_extra
allc=dict(cases); allc.update(cases_extra)
phi=(1+5**.5)/2; z=np.exp(2j*np.pi/5); r2=2**.5
REP={'3':(np.array([[1,-r2,-r2],[-r2,-phi,1/phi],[-r2,1/phi,-phi]])/5**.5,np.diag([1,z,z**4])),
     "3'":(np.array([[-1,r2,r2],[r2,-1/phi,phi],[r2,phi,-1/phi]])/5**.5,np.diag([1,z**2,z**3]))}
yt,yc,yu=0.4454,1.45e-3,2.87e-6; yb,ys,yd=0.606e-2,1.29e-4,0.65e-5
OBS=dict(us=0.2250,cb=0.04182,ub=0.00369); TOL=dict(us=0.10,cb=0.10,ub=0.20)   # generous: 10%,10%,20%
def group(S,T):
    G=[np.eye(3,dtype=complex)]; frontier=[np.eye(3,dtype=complex)]
    while frontier:
        new=[]
        for g in frontier:
            for h in (S,T):
                k=g@h
                if not any(np.allclose(k,x,atol=1e-9) for x in G): G.append(k); new.append(k)
        frontier=new
    return G
def order(g):
    for n in range(1,11):
        if np.allclose(np.linalg.matrix_power(g,n),np.eye(3),atol=1e-8): return n
def eigbasis(g):
    w,v=np.linalg.eig(g); return w,v/np.linalg.norm(v,axis=0)
def leftvecs(cols,ws):   # left singular vectors ordered light->heavy, third = complement
    G=np.column_stack([w*c/np.linalg.norm(c) for c,w in zip(cols,ws)]); U,s,_=np.linalg.svd(G)
    heavy,mid=U[:,0],U[:,1]; light=np.cross(heavy.conj(),mid.conj()); light/=np.linalg.norm(light)
    return np.column_stack([light,mid,heavy])
def ckm(Vu,Vd): return np.abs(Vu.conj().T@Vd)
def chi2(M): return sum(((M[i]-OBS[k])/(TOL[k]*OBS[k]))**2 for k,i in (('us',(0,1)),('cb',(1,2)),('ub',(0,2))))
for K in ('VIII','V','VI','VII'):
    c=allc[K]; S,T=REP[c['L']]; G=group(S,T); assert len(G)==60
    Ya=np.array(c['Ya'],complex); Ys=np.array(c['Ys'],complex)
    Vu=leftvecs([Ya,Ys],[yt,yc])
    # (i) strict
    subs=[]; best=[]
    for g in G:
        n=order(g)
        if n not in (3,5): continue
        w,v=eigbasis(g)
        if any(np.allclose(np.abs(v.conj().T@b[1]),np.eye(3)[list(p)],atol=1e-6) for b in subs for p in itertools.permutations(range(3))): continue
        subs.append((n,v))
    for n,v in subs:
        for p in itertools.permutations(range(3)):
            Vd=v[:,list(p)]; M=ckm(Vu,Vd); best.append((chi2(M),n,M))
    best.sort(key=lambda t:t[0]); nstrict=len(best); npass=sum(b[0]<3 for b in best)
    print("\n=== %s (L ~ %s): STRICT down fixed point: %d distinct stabiliser eigenbases x 6 orderings = %d options; %d pass (chi2<3)"%(K,c['L'],len(subs),nstrict,npass))
    for x2,n,M in best[:3]: print("   order-%d point: |V_us| %.3f |V_cb| %.4f |V_ub| %.4f  chi2 %.1f"%(n,M[0,1],M[1,2],M[0,2],x2))
    # (ii) loose: independent eigen-directions for b and s (plus Dirac directions)
    dirs=[]
    for g in G:
        n=order(g)
        if n==1: continue
        w,v=eigbasis(g)
        for j in range(3):
            if np.sum(np.abs(w-w[j])<1e-6)==1:
                d=v[:,j]
                if not any(abs(abs(np.vdot(d,e))-1)<1e-6 for e in dirs): dirs.append(d)
    nfp=len(dirs); dirs+= [Ya/np.linalg.norm(Ya),Ys/np.linalg.norm(Ys)]
    res=[]
    for i,j in itertools.permutations(range(len(dirs)),2):
        Vd=leftvecs([dirs[i],dirs[j]],[yb,ys]); M=ckm(Vu,Vd); res.append((chi2(M),i,j,M))
    res.sort(key=lambda t:t[0]); npass=sum(r[0]<3 for r in res)
    lab=lambda i: "Y_atm" if i==nfp else "Y_sol" if i==nfp+1 else "fp#%d"%i
    print("   LOOSE: %d fixed-point directions (+Y_atm, Y_sol) -> %d (b,s) pairs; %d pass (chi2<3)"%(nfp,len(res),npass))
    for x2,i,j,M in res[:3]: print("   b=%s s=%s: |V_us| %.3f |V_cb| %.4f |V_ub| %.4f  chi2 %.1f"%(lab(i),lab(j),M[0,1],M[1,2],M[0,2],x2))
    # the 'same operators as up' option: b along Y_atm, s along Y_sol
    M=ckm(Vu,leftvecs([Ya,Ys],[yb,ys])); print("   b,s from the SAME directions as t,c: |V_us| %.4f |V_cb| %.5f |V_ub| %.5f"%(M[0,1],M[1,2],M[0,2]))
