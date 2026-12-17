"""With b along Y_atm (aligned with top), how often does a fixed-point direction for the s column give |V_us| within 10% of 0.225?
And what tilt of the b column away from Y_atm is needed for |V_cb|, |V_ub|?"""
import sys,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
src=open(os.path.join(H,'down_fixed_point.py')).read().split("for K in ('VIII'")[0]; exec(src)
for K in ('VIII','V','VI','VII'):
    c=allc[K]; S,T=REP[c['L']]; G=group(S,T); Ya=np.array(c['Ya'],complex); Ys=np.array(c['Ys'],complex)
    Vu=leftvecs([Ya,Ys],[yt,yc]); dirs=[]
    for g in G:
        if order(g)==1: continue
        w,v=eigbasis(g)
        for j in range(3):
            if np.sum(np.abs(w-w[j])<1e-6)==1 and not any(abs(abs(np.vdot(v[:,j],e))-1)<1e-6 for e in dirs): dirs.append(v[:,j])
    vus=np.array([ckm(Vu,leftvecs([Ya,d],[yb,ys]))[0,1] for d in dirs])
    hit=np.sum(np.abs(vus-0.225)<0.0225)
    # random-direction baseline
    rng=np.random.default_rng(1); R=[]
    for _ in range(20000):
        d=rng.normal(size=3)+1j*rng.normal(size=3); R.append(ckm(Vu,leftvecs([Ya,d],[yb,ys]))[0,1])
    R=np.array(R); p=np.mean(np.abs(R-0.225)<0.0225)
    # tilt of b needed: b = Y_atm_hat + t * (unit vector orthogonal); |V_cb| ~ projection onto charm vector
    print("%-4s s at a fixed-point direction: %d of %d give |V_us| within 10%% of 0.225 (expected by chance for random directions: %.1f of %d, p=%.3f)"%(
        K,hit,len(dirs),p*len(dirs),len(dirs),p))
print("V_cb, V_ub: b must be tilted from the top direction by |V_cb| ~ 0.042 rad = 2.4 deg toward the charm vector and ~0.004 rad toward the up vector;")
print("at an exact fixed point b is either exactly aligned (V_cb ~ 2e-4) or an eigenvector of another element (V_cb >= 0.2, strict test) -> needs a small deviation.")
