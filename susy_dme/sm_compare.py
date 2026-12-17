import sys, json
from scan import solveM, eta
PTS=[('V',0.1),('VI',0.1),('VII',0.1),('VIII',0.1),('II',0.2),('II',0.5),('I',10),('III',10),('IV',10),('IX',0.75)]
out={}
for K,x in PTS[int(sys.argv[1])::2]:
    M,h=solveM(K,x,10,susy=False); th=eta(K,x,M,10,1,susy=False) if M else None
    out['%s|%g'%(K,x)]=dict(M1min=M,thermal=th); print('SM %-4s x=%-5g M1min %s thermal %s'%(K,x,'%.2e'%M if M else 'none','%+.2e'%th if th else '-'),flush=True)
json.dump(out,open('sm_compare_%s.json'%sys.argv[1],'w'),default=float)
