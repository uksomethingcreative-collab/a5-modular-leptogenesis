"""Pre-flight check 3: are the conclusions stable across each case's allowed parameter region, not just the best fit?
Each case has 3 free parameters (m_a, r, eta). We sample them randomly around the paper's best fit and keep points with
Delta chi^2 <= 9 (about 3 sigma for 3 parameters) w.r.t. the case's own minimum, using:
 sin^2 th12 = 0.3036 +- 0.0064 (JUNO 2026), sin^2 th13 = 0.02215 +- 0.00058, Dm21 = 7.388e-5 +- 0.11e-5 (JUNO),
 Dm31 = 2.513e-3 +- 0.020e-3 (NuFIT 6.0 NO); sin^2 th23 required in its 3 sigma range 0.430-0.596; delta free.
For each accepted point we recompute eta_B at the case's benchmark (ordering and mass used for its conclusion) and the
radiative-resonant MSSM sign (tan b = 30, M0 = 1e6), and report the fraction of points that keep the best-fit result."""
import sys, os, numpy as np, warnings, json; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code')); sys.path.insert(0,os.path.join(H,'..','radiative'))
import uls_fix  # noqa
import ulysses
from a5_cases import cases, mnu
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix, angles
from radiative_resonant import run as rrun, eta_res
allc=dict(cases); allc.update(cases_extra)
obs=6.1e-10; rng=np.random.default_rng(7)
D=dict(s12=(0.3036,0.0064),s13=(0.02215,0.00058),dm21=(7.388e-5,0.11e-5),dm31=(2.513e-3,0.020e-3))
# benchmark per case: (model, init, x=M_sol/M_atm, M_light)
bench={'II':('2DME',0,1/3,3e11),'V':('2DME',0,0.1,1e11),'VI':('2DME',0,0.1,1e11),'VII':('2DME',0,0.1,1e11),'VIII':('2DME',0,0.1,1e11),
       'III':('2DME',0,10,2e12),'I':('2DME',0,10,1e12),'IV':('2DME',0,10,1e12),'IX':('2DME',1,0.75,3e11)}
def obsv(c,B,conj):
    m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
    s12,s13,s23,d,w=angles(mm); w=np.sort(w)*1e-3   # eV
    return s12,s13,s23,(w[1]**2-w[0]**2),(w[2]**2-w[0]**2)
def chi2(o):
    s12,s13,s23,dm21,dm31=o
    return sum(((val-D[k][0])/D[k][1])**2 for k,val in zip(['s12','s13','dm21','dm31'],[s12,s13,dm21,dm31]))
def etaB(model,init,c,B,conj,x,Ml):
    Ma,Ms=(Ml,x*Ml) if x>=1 else (Ml/x,Ml)
    ca,cs=h_matrix(c,B,conj,Ma,Ms); cols,M1,M2=((ca,cs),Ma,Ms) if Ma<=Ms else ((cs,ca),Ms,Ma)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    kw=dict(which_param='manual'); kw['initial_abundance']=init
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))
def rad_sign(c,B,conj):
    ca,cs=h_matrix(c,B,conj,1e6,1e6); h,dl=rrun(np.column_stack([ca,cs]),1e6,'MSSM',30); w,V=np.linalg.eigh(dl)
    return np.sign(eta_res(h@V,1e6+w[0],1e6+w[1]))
if __name__=='__main__':
  res={}
  for k in (sys.argv[1:] or ['I','II','III','IV','V','VI','VII','VIII','IX']):
      c0=allc[k]; sc,perm,conj,B,_=basis(c0)
      o0=obsv(c0,B,conj); X0=chi2(o0)
      # local minimum by a quick random search
      best=(X0,c0['ma'],c0['r'],c0['eta'])
      for _ in range(400):
          ma=best[1]*(1+0.02*rng.normal()); r=best[2]*(1+0.02*rng.normal()); et=best[3]+0.01*rng.normal()
          c=dict(c0,ma=ma,r=r,eta=et); X=chi2(obsv(c,B,conj))
          if X<best[0]: best=(X,ma,r,et)
      Xmin=best[0]; acc=[]
      tries=0
      while len(acc)<24 and tries<6000:
          tries+=1
          ma=best[1]*(1+0.06*rng.normal()); r=best[2]*(1+0.15*rng.normal()); et=best[3]+0.06*rng.normal()
          c=dict(c0,ma=ma,r=r,eta=et); o=obsv(c,B,conj)
          if chi2(o)-Xmin<=9 and 0.430<=o[2]<=0.596: acc.append(c)
      model,init,x,Ml=bench[k]
      e0=etaB(model,init,c0,B,conj,x,Ml); s0=rad_sign(c0,B,conj)
      E=np.array([etaB(model,init,c,B,conj,x,Ml) for c in acc]); S=np.array([rad_sign(c,B,conj) for c in acc])
      span=lambda key: (min(cc[key] for cc in acc), max(cc[key] for cc in acc))
      res[k]=dict(n=len(acc),chi2min=Xmin,eta_best=e0,sign_kept=float(np.mean(np.sign(E)==np.sign(e0))),
                  viable_kept=float(np.mean(E>=obs)) if e0>=obs else None,eta_range=[float(E.min()),float(E.max())],
                  rad_sign_best=float(s0),rad_kept=float(np.mean(S==s0)),ma=span('ma'),r=span('r'),eta=span('eta'))
      print("%-4s n=%2d chi2min %.1f | eta range eta/pi %.3f-%.3f r %.3f-%.3f | benchmark eta_B best %+.2e, sign kept %3.0f%%, viable kept %s, range [%+.1e,%+.1e] | radiative MSSM sign %+d kept %3.0f%%"%(
          k,len(acc),Xmin,*span('eta'),*span('r'),e0,100*res[k]['sign_kept'],("%3.0f%%"%(100*res[k]['viable_kept'])) if res[k]['viable_kept'] is not None else " n/a",E.min(),E.max(),s0,100*res[k]['rad_kept']),flush=True)
  json.dump(res,open(os.path.join(H,'fit_region%s.json'%('_'+'_'.join(sys.argv[1:]) if sys.argv[1:] else '')),'w'),indent=1)
