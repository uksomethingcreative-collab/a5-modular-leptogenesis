"""Case VIII at its joint-fit point (x = 0.1, M1 = 2.1e10 GeV; refit/fit_V_VI_VII_VIII.json): every robustness check."""
import sys, os, json, numpy as np, warnings; warnings.filterwarnings("ignore")
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','refit'); sys.path.insert(0,R); os.chdir(R)
from joint import Case, etaB
from flavour_check import run as dme_w
from scatter_split import run as sct
r=[x for x in json.load(open('fit_V_VI_VII_VIII.json'))['VIII']['runs'] if 'chi2' in x][0]
C=Case('VIII'); o,res=C.low(r['ma'],r['r'],r['eta'],r['M1'],r['x']); L,d,_,_=res['at_M2']; e0=etaB(L,*d)
out=dict(M1=d[0],eta_2DME=e0)
out['thermal start']=etaB(L,*d,init=1)
out['2BE2F']=etaB(L,*d,model='2BE2F'); out['2BE3F']=etaB(L,*d,model='2BE3F')
for f in (0.3,3): out['decoherence x%g'%f]=dme_w(L,d[0],d[1],(f,f))
out['scatterings (BDP, all T)']=sct(L,*d,True,True); out['scatterings T<=M1']=sct(L,*d,True,True,1.0)
for k,v in out.items(): print('%-26s %s'%(k,('%.3e'%v)+('' if k in('M1','eta_2DME') else '   ratio %.2f'%(v/e0))))
