import sys, time, numpy as np, warnings; warnings.filterwarnings("ignore")
root=sys.argv[1]
sys.path.insert(0,root+'/check/dme_check'); sys.path.insert(0,root+'/susy_dme')
sys.path.append('/home/claude/a5-modular-leptogenesis/check/dme_check')
import mydme, mssm_dme as S
from pts import hM
for K,x in [('VIII',0.01),('VIII',0.003),('VIII',0.001),('VIII',0.0003),('I',100),('I',300),('I',1000),('I',3000)]:
    h,m1,m2=hM(K,x,1e11); t=time.time()
    try: a='%+.4e'%mydme.solve(h,[m1,m2])
    except Exception as e: a='FAIL %s'%type(e).__name__
    try: b='%+.4e'%S.solve(h,[m1,m2],0,susy=True,tanb=10)
    except Exception as e: b='FAIL %s'%type(e).__name__
    print('%-4s x=%-7g M2/M1=%-7.0f SM %s  MSSM %s (%.1fs)'%(K,x,m2/m1,a,b,time.time()-t),flush=True)
