"""Case VIII prediction region: Markov-chain sampling of (m_a, r, eta) with the low-energy chi^2 of preflight/fit_region.py
(s12, s13, Dm21, Dm31; s23 and delta are predictions). Reports ranges of the predicted quantities at Delta chi^2 <= 1, 4, 9."""
import sys, os, json, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code')); sys.path.insert(0,os.path.join(H,'..','preflight'))
from a5_cases import cases, mnu
from a5_lepto import basis, angles
from fit_region import chi2
c0=cases['VIII']; sc,perm,conj,B,_=basis(c0)
def pred(ma,r,eta):
    c=dict(c0,ma=ma,r=r,eta=eta); m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
    s12,s13,s23,d,w=angles(mm); w=np.sort(w)*1e-3
    o=(s12,s13,s23,w[1]**2-w[0]**2,w[2]**2-w[0]**2)
    mbb=abs(mm[0,0])   # meV (mnu in meV)
    return dict(chi2=chi2(o),s12=s12,s13=s13,s23=s23,delta=d%360,m1=w[0]*1e3,m2=w[1]*1e3,m3=w[2]*1e3,sum=w.sum()*1e3,mbb=mbb)
rng=np.random.default_rng(11); p=np.array([c0['ma'],c0['r'],c0['eta']]); cur=pred(*p); best=cur; S=[]
step=np.array([0.004*p[0],0.006*p[1],0.003])
for it in range(60000):
    q=p+step*rng.normal(size=3); n=pred(*q)
    if np.log(rng.random())< -0.5*(n['chi2']-cur['chi2'])/2.0:   # tempered (T=2) to explore to Delta chi^2 ~ 9
        p,cur=q,n
    if it%5==0: S.append(dict(cur,ma=p[0],r=p[1],eta=p[2]))
    if cur['chi2']<best['chi2']: best=dict(cur,ma=p[0],r=p[1],eta=p[2])
X=best['chi2']; print("best fit chi2 %.3f  ma %.3f r %.4f eta/pi %.4f"%(X,best['ma'],best['r'],best['eta']))
print({k:round(best[k],4) for k in ('s12','s13','s23','delta','m2','m3','sum','mbb')})
for dc in (1,4,9):
    sel=[s for s in S if s['chi2']-X<=dc]
    print("Delta chi2 <= %d (%d samples): "%(dc,len(sel))+"  ".join("%s %.4g-%.4g"%(k,min(s[k] for s in sel),max(s[k] for s in sel)) for k in ('s12','s23','delta','sum','mbb')))
json.dump(dict(best=best,samples=S[::10]),open('region.json','w'),default=float)
