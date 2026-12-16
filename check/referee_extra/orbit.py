from a5grp import *
Y2p_i=np.array([1,-0.558,-0.316])
S3p=[S for S in find3p() if np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)][0]
def group(S,T):
    G=[np.eye(3,dtype=complex)]; frontier=[G[0]]
    while frontier:
        new=[]
        for A in frontier:
            for B in (S,T):
                C=A@B
                if not any(np.allclose(C,D) for D in G): G.append(C); new.append(C)
        frontier=new
    return G
G3=group(S3.astype(complex),T3); G3p=group(S3p.astype(complex),T3p); print(len(G3),len(G3p))
def fixvec(S,T,k,pt):
    if pt=='i':
        lam=1j**(-k); wv,vv=np.linalg.eig(S)
    else:
        lam=(np.exp(2j*pi/3)+1)**(-k); wv,vv=np.linalg.eig(S@T)
    idx=np.where(abs(wv-lam)<1e-6)[0]; return vv[:,idx]
# Structural test for case I: weight-2 at i, rep 3: -1 eigenspace basis
E=fixvec(S3,T3,2,'i'); R=rho([[1,2],[1,3]],S3,T3)
print("wt2 3 eigenspace dim",E.shape[1])
for j in range(E.shape[1]):
    v=R@E[:,j]; print("  rho(gam) basis vec %d:"%j, np.round(v,4))
# general combination a*E0+b*E1 : components 2,3 equal?
M=R@E; print("  comps2-3 difference rows:",np.round(M[1]-M[2],6))
Ep=fixvec(S3p,T3p,2,'i'); print("3' wt2 eigenspace dim",Ep.shape[1])
# Orbit membership
def best_match(target,S,T,G,k,pt,Yfix=None):
    t=np.array(target,complex); t=t/t[0]; best=(9,None)
    if Yfix is None: Yfix=fixvec(S,T,k,pt)[:,0]
    for A in G:
        v=A@Yfix
        if abs(v[0])<1e-8: continue
        v=v/v[0]; d=np.max(abs(v-t))
        if d<best[0]: best=(d,v)
    return best
Y2i=np.array([1,2.140,0.148],complex)
tests={
 'I Ya (3,wt2,i)':([1,(-3+11j)/(13*r2),(-3+11j)/(13*r2)],S3,T3,G3,2,'i',Y2i),
 'I Ys (3,wt4,w)':([1,0.239,-2.090],S3,T3,G3,4,'w',None),
 'IV Ya (3p,wt2,i)':([1,-0.558,-0.316],S3p,T3p,G3p,2,'i',Y2p_i),
 'IV Ys (3p,wt4,w)':([1,0.585*e(4/5),0.855*e(1/5)],S3p,T3p,G3p,4,'w',None),
 'V Ya (3,wt2,i)':([1,0.148*e(4/5),2.140*e(-4/5)],S3,T3,G3,2,'i',Y2i),
 'V Ys (3,wt4,w)':([1,0.585*e(2/5),0.855*e(3/5)],S3,T3,G3,4,'w',None),
 'V Ys as 3p wt4':([1,0.585*e(2/5),0.855*e(3/5)],S3p,T3p,G3p,4,'w',None),
 'VI Ya (3p,wt2,i)':([1,0.558*e(1/5),0.316*e(-1/5)],S3p,T3p,G3p,2,'i',Y2p_i),
 'VI Ys (3p,wt4,w)':([1,0.585*e(2/5),0.855*e(3/5)],S3p,T3p,G3p,4,'w',None),
}
for k,(t,S,T,G,wt,pt,Yf) in tests.items():
    d,v=best_match(t,S,T,G,wt,pt,Yf); print("%-18s best orbit dist %.4f  %s"%(k,d,show(v) if v is not None else ''))
# Case I alternatives for comp 3 within the orbit: list all orbit vectors with same comp2
t2=(-3+11j)/(13*r2)
for A in G3:
    v=A@Y2i
    if abs(v[0])>1e-8:
        v=v/v[0]
        if abs(v[1]-t2)<3e-3: print("orbit vec with comp2 match:",show(v))
