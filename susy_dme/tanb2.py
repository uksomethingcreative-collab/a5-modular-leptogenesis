import sys
from scan import solveM, eta
P=[('VIII',0.1),('V',0.1),('VII',0.1),('VI',0.1),('II',0.2),('I',10),('III',10),('IV',10)][int(sys.argv[1])::2]
for K,x in P:
    M,h=solveM(K,x,2.0); th=eta(K,x,M,2.0,1) if M else None
    print('tanb=2 %-4s x=%-4g M1min %s thermal %s'%(K,x,'%.2e'%M if M else 'none','%+.2e'%th if th else '-'),flush=True)
