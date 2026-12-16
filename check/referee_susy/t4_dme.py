from common import *
from susy_uls import run
for k,x in [('IX',0.7),('II',0.7),('II',0.5),('VIII',0.1)]:
    for M1 in [1e11,3e11,1e12]:
        h,Ma,Mb=build_h(k,x,M1)
        d,_=run(h,Ma,Mb,susy=False,model='2DME')
        print(k,x,"%.0e"%M1,"2DME SM %+.3e"%d.real)
