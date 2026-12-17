import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","check","dme_check"))
"""Sneutrino-era washout systematic: rescale total washout by 2/3 and 2 (the factor-2 enhancement replaced by 4/3 or 4,
the range quoted in note Section 5) at the tan b = 10 minimum-M1 points; report eta/eta(standard)."""
import json, sys, numpy as np
from pts import hM
import mssm_dme as S
d={**json.load(open('scan_V.json')),**json.load(open('scan_I.json'))}
pts=[('V',0.1),('VI',0.1),('VII',0.1),('VIII',0.1),('II',0.2),('I',10),('III',10),('IV',10)][int(sys.argv[1])::2]
for K,x in pts:
    M=d['%s|%g|10'%(K,x)]['M1min']; h,m1,m2=hM(K,x,M)
    e=[S.solve(h,[m1,m2],0,susy=True,tanb=10,wfac=w) for w in (1.0,2/3,2.0)]
    print('%-4s x=%-4g M1=%.2e  eta(std) %.2e  x(2/3 washout) %.2f  x(2 washout) %.2f'%(K,x,M,e[0],e[1]/e[0],e[2]/e[0]),flush=True)
