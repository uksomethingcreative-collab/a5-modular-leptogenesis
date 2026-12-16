import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
Tsph=131.7
print("Sphaleron freeze-out test (mine, no spectators, PU eps_mix): eta(z_end=1000) vs eta(z_sph=M/131.7)")
for M,d in [(1e3,1e-9),(1e3,1e-12),(1e4,1e-8)]:
  for k in right:
    h,Ms=build_h(k,M,d,right[k])
    a=solve(h,Ms); b=solve(h,Ms,zmax=M/Tsph)
    print("M=%.0e d=%.0e %-4s z_sph=%.1f eta_1000 %.3e eta_sph %.3e ratio %.2f"%(M,d,k,M/Tsph,a,b,b/a),flush=True)
