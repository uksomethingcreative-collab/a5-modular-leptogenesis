import sys, time, importlib, numpy as np, warnings; warnings.filterwarnings("ignore")
root=sys.argv[1]
sys.path.insert(0,root+'/check/dme_check'); sys.path.insert(0,root+'/susy_dme')
sys.path.append('/home/claude/a5-modular-leptogenesis/check/dme_check')  # pts, a5_lepto from the repo
import mydme, mssm_dme as S
from pts import hM
pts=[('VIII',0.1,1e10),('VII',0.1,2e10),('II',0.2,4e10),('V',0.1,4e10),('I',10,3e11),('IV',10,4e11),('III',3,1e12)]
for K,x,M1 in pts:
    h,m1,m2=hM(K,x,M1)
    t=time.time()
    a=mydme.solve(h,[m1,m2]); b=S.solve(h,[m1,m2],0,susy=True,tanb=10); c=S.solve(h,[m1,m2],1,susy=True,tanb=2)
    print('%-4s %-4g SM %+.6e  MSSM10 %+.6e  MSSM2th %+.6e  (%.1fs)'%(K,x,a,b,c,time.time()-t),flush=True)
