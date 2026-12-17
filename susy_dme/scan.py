"""MSSM density-matrix scan: for each case, ordering x and tan b, the smallest M1 with eta_B = 6.12e-10 from zero
initial abundance (log-secant solve; eta ~ M1 at fixed x), then eta_B from a thermal start at that M1.
Light-neutrino parameters: the source paper's fits (a5_lepto.h_matrix), as in note Section 5."""
import sys, os, json, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','check','dme_check'))
import mssm_dme as S
from pts import hM
OBS=6.12e-10
SET={'V':(0.1,0.3,0.5,3),'VI':(0.1,0.3,0.5,3),'VII':(0.1,0.3,0.5,3),'VIII':(0.1,0.3,0.5,3),'II':(0.2,0.3,0.5,3),
     'I':(0.3,3,10),'III':(0.3,3,10),'IV':(0.3,3,10),'IX':(0.3,0.75,3)}
def eta(K,x,M1,tb,init,susy=True):
    # hM takes Ml = M_atm if x>=1 else M_sol, i.e. always the lighter mass
    h,m1,m2=hM(K,x,M1); return S.solve(h,[m1,m2],init,susy=susy,tanb=tb)
def solveM(K,x,tb,susy=True,M0=1e11):
    M=M0; e=eta(K,x,M,tb,0,susy); hist=[(M,e)]
    if e<=0:
        M=M0*10; e=eta(K,x,M,tb,0,susy); hist.append((M,e))
        if e<=0: return None,hist
    for _ in range(7):
        Mn=M*OBS/e
        if Mn>3e13: return None,hist
        if Mn<1e7: Mn=1e7
        en=eta(K,x,Mn,tb,0,susy); hist.append((Mn,en))
        if en<=0:   # sign change on the way: bisect in log M between M and Mn
            lo,hi=sorted([M,Mn]); 
            return None,hist
        if abs(np.log(en/OBS))<0.03: return Mn,hist
        M,e=Mn,en
    return M,hist
if __name__=="__main__":
    ks=sys.argv[1].split(','); tbs=[5,10,30]; out={}
    for K in ks:
        for x in SET[K]:
            for tb in tbs:
                Mmin,hist=solveM(K,x,tb)
                th=eta(K,x,Mmin,tb,1) if Mmin else None
                rec=dict(K=K,x=x,tanb=tb,M1min=Mmin,eta_thermal=th,hist=hist)
                out['%s|%g|%g'%(K,x,tb)]=rec
                print('%-4s x=%-5g tanb=%-3g M1min=%s thermal-start eta=%s  (evals %d)'%(K,x,tb,'%.2e'%Mmin if Mmin else ' none ','%+.2e'%th if th else '-',len(hist)),flush=True)
    json.dump(out,open('scan_%s.json'%ks[0],'w'),indent=1,default=float)
