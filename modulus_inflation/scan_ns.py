"""Highest n_s the King-Wang modular hilltop (H = 1 + alpha delta) reaches at the self-consistent N* ~ 49.5
(modulus reheating T_RH ~ 1e8-1e9 GeV), scanning A and alpha. Also at N = 55 for reference."""
import sys, numpy as np, itertools
from kw_inflation import run
part=int(sys.argv[1]); out=[]
grid=list(itertools.product(np.linspace(3.600,3.700,9),np.linspace(-8e-3,1e-3,10)))[part::2]
for A,al in grid:
    try: r=run(A,al,49.5)
    except Exception: continue
    if not np.isfinite(r['ns']): continue
    out.append((r['ns'],A,al,r['r'])); 
out.sort(reverse=True)
for o in out[:4]: print("n_s %.4f  A %.4f alpha %.2e  r %.1e"%o, flush=True)
