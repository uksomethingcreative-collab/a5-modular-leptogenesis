"""Verify every A5 alignment vector used (cases I-IX) from first principles.
At a fixed point tau = gamma(tau0) (tau0 = i or omega), with stabiliser h = gamma h0 gamma^-1 = [[a,b],[c,d]], a weight-k
modular-form multiplet in rep r satisfies  Y(tau) = (c tau + d)^k rho_r(h) Y(tau).  So Y(tau) is an eigenvector of rho_r(h)
with eigenvalue (c tau+d)^-k. A5 has exactly one 3 and one 3' at weight 2 and at weight 4, so where that eigenspace is
1-dimensional the alignment is fixed by symmetry alone. Where it is 2-dimensional (weight 2), the actual weight-2 forms are
evaluated (Siegel-function construction of check/referee_extra/forms2.py). Compared with the vectors in code/a5_cases*.py
(paper's printed alignments), allowing for the 2<->3 component swap of the implicit singlet contraction."""
import sys, os, io, contextlib, numpy as np, itertools
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','check','referee_extra'); sys.path.insert(0,R); sys.path.insert(0,os.path.join(H,'..','code'))
with contextlib.redirect_stdout(io.StringIO()):
    from a5grp import S3,T3,T3p,find3p,rho,pi
    import forms2
from a5_cases import cases
from a5_cases_extra import cases_extra
allc=dict(cases); allc.update(cases_extra)
Y2p_i=np.array([1,-0.558,-0.316]); S3p=[S for S in find3p() if np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)][0]
REP={'3':(S3,T3),"3'":(S3p,T3p)}
I=1j; W=np.exp(2j*np.pi/3)
# (L rep, tau_atm, tau_sol) as stated in the paper (Sec. 5.1.1); Y_atm weight 2, Y_sol weight 4 (assignments 5.11a/c)
spec={'I':("3",7/10+I/10,5/2+I*np.sqrt(3)/2),'II':("3",-13/34+I/34,-1/2+I/2),'III':("3",8/13+I/13,I),
      'IV':("3'",I,7/2+I*np.sqrt(3)/2),'V':("3",-17/29+I/29,7/2+I*np.sqrt(3)/6),'VI':("3'",4+I,1/2+I*np.sqrt(3)/2),
      'VII':("3",7/2+I/2,I),'VIII':("3'",I,63/26+I*np.sqrt(3)/78),'IX':("3",8/13+I/13,I)}
def mob(g,t): (a,b),(c,d)=g; return (a*t+b)/(c*t+d)
def find_gamma(tau):
    for N in range(1,40):
        for a,b,c,d in itertools.product(range(-N,N+1),repeat=4):
            if a*d-b*c!=1: continue
            for t0,h0 in ((I,np.array([[0,-1],[1,0]])),(W,np.array([[0,-1],[1,1]]))):
                if abs(mob(((a,b),(c,d)),t0)-tau)<1e-9: return np.array([[a,b],[c,d]]),t0,h0
    raise ValueError(tau)
def stab(tau):
    g,t0,h0=find_gamma(tau); gi=np.array([[g[1,1],-g[0,1]],[-g[1,0],g[0,0]]]); h=g@h0@gi
    return h,t0
def predicted(rep,k,tau):
    S,T=REP[rep]; h,t0=stab(tau); Rh=rho(h.tolist(),S,T)
    lam=(h[1,0]*tau+h[1,1])**(-k)
    w,V=np.linalg.eig(Rh); idx=np.where(abs(w-lam)<1e-6)[0]
    if len(idx)==1: v=V[:,idx[0]]; return v/v[0],'symmetry (1-dim eigenspace)'
    if k==2:
        G=forms2.elements(S,T); best=None
        for a,v0 in (((0,1),np.array([1,0,0])),((1,0),np.array([0,1,0])),((1,1),np.array([1,1,1]))):
            y=forms2.Yvec(S,T,a,v0,tau,G)
            if np.max(abs(y))>1e-8: best=y; break
        return best/best[0],'explicit weight-2 forms (eigenspace dim %d)'%len(idx)
    return None,'eigenspace dim %d, weight %d: not determined'%(len(idx),k)
def match(v,paper):
    paper=np.array(paper,complex)/paper[0]
    d1=np.max(abs(v-paper)); d2=np.max(abs(v[[0,2,1]]-paper))
    return min(d1,d2),('as printed' if d1<=d2 else 'components 2,3 swapped')
worst=0
for k_,(rep,ta,ts) in spec.items():
    c=allc[k_]
    for lab,k,tau,paper in (('Y_atm',2,ta,c['Ya']),('Y_sol',4,ts,c['Ys'])):
        v,how=predicted(rep,k,tau)
        if v is None: print("%-4s %s: %s"%(k_,lab,how)); continue
        d,orient=match(v,paper); worst=max(worst,d)
        print("%-4s %s (rep %s, wt %d, tau=%s): max |diff| vs paper = %.1e (%s) [%s]"%(k_,lab,rep,k,np.round(tau,4),d,orient,how))
print("\nWORST deviation from the paper's printed vectors (3-digit precision expected ~1e-3): %.1e"%worst)

# Charged-lepton matrices: at tau_l = omega-type point (stabiliser ST), U_l must diagonalise rho(ST) (residual Z3)
from a5_cases import Ul
for rep in ['3',"3'"]:
    S,T=REP[rep]; D=Ul[rep].conj().T@(S@T)@Ul[rep]
    off=np.max(abs(D-np.diag(np.diag(D)))); uni=np.max(abs(Ul[rep].conj().T@Ul[rep]-np.eye(3)))
    print("U_l(%s): off-diagonal of U^+ rho(ST) U = %.1e ; unitarity defect %.1e"%(rep,off,uni))
