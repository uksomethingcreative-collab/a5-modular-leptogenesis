import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
from a5_resonant import eta as uleta
for (M,d) in [(1e6,1e-8),(1e6,1e-11),(1e6,1e-13),(1e3,1e-12),(1e3,1e-14)]:
  for k in ['I','II','IX']:
    h,Ms=build_h(k,M,d,'atm'); c=allc[k]; sc,perm,conj,B,_=basis(c)
    a=solve(h,Ms,spect=True,osc=True); u2=uleta('2RESsp',c,B,conj,M,d,'atm')
    a2=solve(h,Ms,osc=False); u1=uleta('2RESmix',c,B,conj,M,d,'atm')
    print("M=%.0e d=%.0e %-3s mine(spect+osc) %+.3e vs 2RESsp %+.3e (r %.3f) | mine(mix) %+.3e vs 2RESmix %+.3e (r %.3f)"%(M,d,k,a,u2,a/u2,a2,u1,a2/u1),flush=True)
