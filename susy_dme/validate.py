import sys, os, numpy as np, time, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','check','dme_check')); sys.path.insert(0,os.path.join(H,'..','susy'))
import mssm_dme as S, mydme
from pts import hM
import susy_uls
# 1. SM limit = mydme exactly
for K,x,Ml,i in [('II',0.2,2e11,0),('I',10,1e12,0),('VII',0.1,1e11,1)]:
    h,M1,M2=hM(K,x,Ml); t=time.time(); a=S.solve(h,[M1,M2],i); b=mydme.solve(h,[M1,M2],i)
    print("SM limit %-4s %.6e %.6e ratio %.9f (%.1fs)"%(K,a,b,a/b,time.time()-t))
# 2. MSSM eps diagonal vs the separately written ULYSSES patch (susy/susy_uls.py), tan b = 10
import ulysses
for K,x,Ml in [('II',0.2,2e11),('III',10,1e12),('V',0.1,1e11)]:
    h,M1,M2=hM(K,x,Ml); sb=np.sin(np.arctan(10.)); hs=h/sb
    u=susy_uls.patch(ulysses.selectModel('2BE2F',which_param='manual',vev=174*sb),True)
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for a in range(3):
        for b in range(3): p['Y%d%d_mag'%(a+1,b+1)]=abs(hs[a,b]); p['Y%d%d_phs'%(a+1,b+1)]=np.angle(hs[a,b])
    u.setParams(p)
    e_u=np.array([np.real(u.epsilon1ab(a,a)) for a in range(3)]); e_m=np.real(np.diag(S.eps_matrix(hs[:,:2],[M1,M2],0,True)))
    print("eps1 MSSM %-4s ULYSSES-patch %s  mine %s"%(K,np.array2string(e_u,precision=4),np.array2string(e_m,precision=4)))
# 3. hierarchical ratio eps_MSSM/eps_SM (same h) -> 2
h,M1,M2=hM('V',0.001,1e10)
print("hierarchical eps1 ratio MSSM/SM (same h):", np.round(np.real(np.trace(S.eps_matrix(h,[M1,M2],0,True))/np.trace(S.eps_matrix(h,[M1,M2],0,False))),4))
