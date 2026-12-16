"""High-mass check for A5 cases I and IV: above ~1e12 GeV the unflavoured (one-flavour) regime applies. Uses 2BE1F."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
import ulysses
from a5_cases_extra import cases_extra as cases
from a5_lepto import basis, h_matrix
obs=6.1e-10
for k in ['I','IV']:
    c=cases[k]; sc,perm,conj,B,_=basis(c)
    for x in [1.5,3,10,30,100]:
        row=[]
        for l in [11.5,12,12.5,13,13.5]:
            Ma=10**l; Ms=x*Ma
            ca,cs=h_matrix(c,B,conj,Ma,Ms); h=np.zeros((3,3),complex); h[:,0]=ca; h[:,1]=cs
            p={'m':-30,'M1':l,'M2':np.log10(Ms),'M3':18.5}
            for i in range(3):
                for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
            u=ulysses.selectModel('2BE1F',which_param='manual'); u.setParams(p); row.append(float(np.real(u.EtaB)))
        print("%-3s x=%-4g 2BE1F eta_B at M_lighter=10^[11.5,12,12.5,13,13.5]: %s"%(k,x," ".join("%+.2e"%v for v in row)))
