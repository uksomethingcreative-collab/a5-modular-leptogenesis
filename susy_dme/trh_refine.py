import sys, json
from trh import zfor
for K,x,grid in [('VIII',0.1,(2.8e10,3.3e10,5e10,6e10)),('VII',0.1,(3e10,5e10,6e10)),('VI',0.1,(6e10,1e11,1.2e11))]:
    for M1 in grid:
        z=zfor(K,x,M1); print(K,x,'M1 %.1e z_RH %s T_RH %s'%(M1,'%.2f'%z if z else '-','%.2e'%(M1/z) if z else '-'),flush=True)
