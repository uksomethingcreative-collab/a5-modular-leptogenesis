import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','radiative'))
from mine import *
import radiative_resonant as RR
print("T3: SM, theirs (diag of M0*1+delta) vs mine (diag of delta); also their run() with yt=0 noise floor")
for M0 in [1e4,1e6]:
  for k in order:
    h0=h0_of(k,M0)
    h,M=RR.run(h0,M0,'SM',0); m,V=RR.takagi(M); i=np.argsort(m); m=m[i]; V=V[:,i]; eT=RR.eta_res(h@V,m[0],m[1])
    hM,dl=rge_simple(h0,M0,'SM',0); Ms,ev,R=takagi2(dl,M0); hm=hM@R
    eU=RR.eta_res(hm,Ms[0],Ms[1]); eM=solve(hm,Ms[0],Ms[1],ev[1]-ev[0])
    hz,dz=rge_simple(h0,M0,'SM',0,yt=0.0); Mz=M0*np.eye(2)+dz; mz,Vz=RR.takagi(Mz.astype(complex)); iz=np.argsort(mz); mz=mz[iz]; Vz=Vz[:,iz]
    e0=RR.eta_res(hz@Vz,mz[0],mz[1])
    # MSSM10 mine for ratio
    hM2,dl2=rge_simple(h0,M0,'MSSM',10); Ms2,ev2,R2=takagi2(dl2,M0); e10=solve(hM2@R2,Ms2[0],Ms2[1],ev2[1]-ev2[0])
    print("M0 %.0e %-4s theirs %+.2e | mine(ULY) %+.2e mine(own) %+.2e | their pipeline at yt=0 (noise) %+.1e | SM/MSSM10 %+.4f"%(M0,k,eT,eU,eM,e0,eM/e10))
