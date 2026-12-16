import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
from a5_resonant import eta as uleta
print("mstar(GeV)=%.3e"%mstar)
M,d=1e6,1e-8
for k in ['I','II','III','IV','V','VI','VII','VIII','IX']:
  for lighter in ['sol','atm']:
    h,Ms=build_h(k,M,d,lighter)
    a=solve(h,Ms); b=solve(h,Ms,spect=True)
    c=allc[k]; sc,perm,conj,B,_=basis(c)
    u1=uleta('2RESmix',c,B,conj,M,d,lighter); u2=uleta('2RESsp',c,B,conj,M,d,lighter)
    print("%-4s %s-lighter  mine(no spect) %+.3e  mine(spect) %+.3e | ULY 2RESmix %+.3e 2RESsp %+.3e  ratio mix %.2f sp %.2f"%(k,lighter,a,b,u1,u2,a/u1,b/u2),flush=True)
