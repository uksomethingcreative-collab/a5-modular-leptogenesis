"""Run the joint fit for given cases. For each case and mass ratio x = M_sol/M_atm:
 1. minimise the low-energy chi^2 (JUNO s12, Dm21; s13; Dm31) over (m_a, r, eta) with GUT-scale inputs and SM running;
 2. solve the lighter heavy-neutrino mass M1 so that ULYSSES gives eta_B = 6.12e-10;
 3. repeat once (M1 feeds back into the running through the Yukawa size).
Reports chi^2, predicted s23, delta, m_bb, and the fitted heavy masses, next to the paper's low-scale fit."""
import sys, json, numpy as np
from scipy.optimize import minimize
from joint import Case, chi2, etaB, ETA_OBS, KR
SET={'V':(0.1,0.2,0.5),'VI':(0.1,0.2,0.5),'VII':(0.1,0.2,0.5),'VIII':(0.1,0.2,0.5),'II':(0.25,1/3,0.5),
     'I':(3,10),'III':(3,10),'IV':(3,10),'IX':(0.75,)}
INIT={'IX':1}
def mbb(res):
    m=-(KR.V246**2/4)*res['kap']; w,Ue=np.linalg.eigh(res['Ye'].conj().T@res['Ye']); mp=Ue.T@m@Ue
    return abs(mp[0,0])*1e12   # meV
def fit_case(k):
    C=Case(k); c=C.c0; out=[]
    t=C.tree(c['ma'],c['r'],c['eta'])
    paper=dict(s23=c['pred']['s23'],delta=(c['pred']['d']*180+180)%360-180)
    for x in SET[k]:
        Ml=3e11 if x>1 else (1e11 if x<0.3 else 2e11); p=np.array([c['ma'],c['r'],c['eta']]); init=INIT.get(k,0)
        rec=None
        for it in range(2):
            f=lambda q: chi2(C.low(q[0],q[1],q[2],Ml,x)[0])
            q=minimize(f,p,method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-4,maxiter=400,initial_simplex=np.array([p,p*[1.03,1,1],p*[1,1.03,1],p+[0,0,0.01]]))).x
            p=q; o,res=C.low(*q,Ml,x); lamU,d,_,_=res['at_M2']
            # solve log eta_B(log M1) = log eta_obs by secant; eta_B ~ M1 at fixed light parameters
            def eB(M):
                o_,r_=C.low(*q,M,x); L,dd,_,_=r_['at_M2']; return etaB(L,dd[0],dd[1],init=init)
            e1=eB(Ml)
            if e1<=0: rec=dict(x=x,sign='wrong',eta_at_M=e1,M=Ml); break
            M2_=Ml*ETA_OBS/e1; e2=eB(M2_)
            for _ in range(4):
                if e2<=0: break
                s=(np.log(e2)-np.log(e1))/(np.log(M2_)-np.log(Ml)) if M2_!=Ml else 1.0
                Mn=M2_*np.exp((np.log(ETA_OBS)-np.log(e2))/max(s,0.2)); Ml,e1,M2_=M2_,e2,Mn; e2=eB(M2_)
                if abs(np.log(e2/ETA_OBS))<0.02: break
            Ml=M2_
        if rec is None:
            o,res=C.low(*p,Ml,x); lamU,d,_,_=res['at_M2']
            rec=dict(x=x,chi2=chi2(o),ma=p[0],r=p[1],eta=p[2],s12=float(np.sin(np.radians(o['t12']))**2),s23=float(np.sin(np.radians(o['t23']))**2),
                     delta=float(o['delta']),mbb=mbb(res),sum_m=float(o['m'].sum()*1e3),M1=float(d[0]),M2=float(d[1]),eta_B=float(e2))
        out.append(rec); print(k,rec,flush=True)
    return dict(paper=paper,tree_fit_low=dict(s23=t['s23'],delta=(t['delta']+180)%360-180),runs=out)
if __name__=="__main__":
    res={}
    for k in sys.argv[1:]: res[k]=fit_case(k)
    json.dump(res,open('fit_%s.json'%'_'.join(sys.argv[1:]),'w'),indent=1,default=float)
