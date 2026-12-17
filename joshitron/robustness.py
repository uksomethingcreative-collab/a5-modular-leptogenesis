"""How exactly must case VIII's three moduli sit at their fixed points?
A deviation u of a modulus from its fixed point adds O(u) components along the other residual-symmetry eigen-directions
(and O(u^2) along the third). We model this generically: each of Y_atm, Y_sol and the charged-lepton basis U_l gets a
perturbation of size a*u (a log-uniform in [0.3,3], random direction orthogonal to the original, random phase), then the
three free parameters (m_a, r, eta) are REFITTED to the oscillation data (s12, s13, Dm21, Dm31), and the shifts in the
predicted delta and sin^2 theta23 are recorded. All three moduli are displaced together by the same |u|."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code')); sys.path.insert(0,os.path.join(H,'..','preflight')); sys.path.insert(0,os.path.join(H,'..','gut'))
from a5_cases import cases, mnu; from a5_lepto import basis, angles; from fit_region import chi2
from leakage import R
from scipy.optimize import minimize
c0=cases['VIII']; sc,perm,conj,B,_=basis(c0); rng=np.random.default_rng(9)
def predict(Ya,Ys,Rl,p0):
    def mm(p):
        c=dict(c0,Ya=list(Ya),Ys=list(Ys),ma=p[0],r=p[1],eta=p[2]); m,_,_=mnu(c,False); x=B@m@B.T; x=x.conj() if conj else x
        return Rl.conj().T@x@Rl.conj()
    def obs(p):
        s12,s13,s23,d,w=angles(mm(p)); w=np.sort(w)*1e-3; return (s12,s13,s23,w[1]**2-w[0]**2,w[2]**2-w[0]**2),d
    f=lambda p: chi2(obs(p)[0])
    p=minimize(f,p0,method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6,maxiter=600)).x
    o,d=obs(p); return o[2],d%360,f(p)
def perturb(v,u):
    v=np.array(v,complex); n=v/np.linalg.norm(v)
    w=rng.normal(size=3)+1j*rng.normal(size=3); w-=np.vdot(n,w)*n; w/=np.linalg.norm(w)
    a=np.exp(rng.uniform(np.log(0.3),np.log(3)))
    return v+a*u*np.linalg.norm(v)*w
p0=np.array([c0['ma'],c0['r'],c0['eta']])
s23_0,d_0,x0=predict(c0['Ya'],c0['Ys'],np.eye(3),p0)
print("unperturbed refit: s23 %.4f delta %.2f chi2 %.3f"%(s23_0,d_0,x0))
print("|u| (all three moduli)   max|d delta| (median)   max|d s23| (median)   worst chi2")
for u in (1e-5,1e-4,1e-3,3e-3,1e-2):
    dd=[];ds=[];xs=[]
    for _ in range(60):
        a1,a2=np.exp(rng.uniform(np.log(0.3),np.log(3),2)); pr=rng.permutation(3); t=[0,0,0]; t[pr[0]]=a1*u; t[pr[1]]=a2*u*u
        Rl=R(t[0],t[1],t[2],2*np.pi*rng.random(3))
        s23,d,x=predict(perturb(c0['Ya'],u),perturb(c0['Ys'],u),Rl,p0)
        dd.append(abs((d-d_0+180)%360-180)); ds.append(abs(s23-s23_0)); xs.append(x)
    print("%-24g %6.3f deg (%.3f)       %.5f (%.5f)      %.2f"%(u,max(dd),np.median(dd),max(ds),np.median(ds),max(xs)))
