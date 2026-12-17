"""Lowest reheating temperature for each case (MSSM density matrix, tan b = 10): instant reheating at T_RH, zero
heavy-(s)neutrino abundance and zero asymmetry at z_RH = M1/T_RH. For each M1 on a grid, find z_RH with eta_B = 6.12e-10
(eta falls as z_RH grows), T_RH = M1/z_RH; then minimise T_RH over M1."""
import sys, os, json, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','check','dme_check'))
import mssm_dme as S
from pts import hM
from scipy.optimize import brentq
OBS=6.12e-10
def eta(K,x,M1,zrh,tb=10):
    h,m1,m2=hM(K,x,M1); return S.solve(h,[m1,m2],0,susy=True,tanb=tb,zmin=zrh)
def zfor(K,x,M1):
    # eta(z_RH) decreasing; bracket in log z
    lz=np.log(1e-3); e0=eta(K,x,M1,1e-3)
    if e0<OBS: return None
    hi=np.log(1e-3)
    for lz in np.log([0.1,0.3,1,2,4,8,16]):
        e=eta(K,x,M1,np.exp(lz))
        if e<OBS: break
        hi=lz
    else: return None
    f=lambda l: np.log(max(eta(K,x,M1,np.exp(l)),1e-30)/OBS)
    return np.exp(brentq(f,hi,lz,xtol=0.03))
if __name__=="__main__":
    PTS=[('VIII',0.1),('VII',0.1),('VI',0.1),('II',0.2),('V',0.1)][int(sys.argv[1])::2]
    out={}
    for K,x in PTS:
        rows=[]
        for M1 in (1e10,2e10,4e10,8e10,1.6e11):
            z=zfor(K,x,M1); T=M1/z if z else None; rows.append((M1,z,T))
            print(K,x,'M1 %.1e z_RH %s T_RH %s'%(M1,'%.2f'%z if z else '-','%.2e'%T if T else '-'),flush=True)
        good=[r for r in rows if r[2]]; best=min(good,key=lambda r:r[2]) if good else None
        out[K]=dict(x=x,rows=rows,best=best); print(K,'BEST',best,flush=True)
    json.dump(out,open('trh_%s.json'%sys.argv[1],'w'),default=float)
