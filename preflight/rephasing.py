"""Pre-flight check 1: physical results must not depend on unphysical phases.
 - lepton-doublet rephasing: h -> diag(e^{i a_e}, e^{i a_mu}, e^{i a_tau}) h  (random phases)
 - heavy-neutrino sign flips: h[:,i] -> -h[:,i]  (the only rephasings allowed with real positive M_i)
eta_B is computed for each case with 2DME (zero and thermal start), 2BE2F (with the eps_ee fix), 2BE3F and 2RESmix."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code'))
import uls_fix  # noqa
import ulysses
from a5_cases import cases
from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix
allc=dict(cases); allc.update(cases_extra)
rng=np.random.default_rng(1)
def eta(model,h,M1,M2,init=0):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}; HH=np.zeros((3,3),complex); HH[:,:2]=h
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(HH[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(HH[i,j])
    kw=dict(which_param='manual')
    if model=='2DME': kw['initial_abundance']=init
    u=ulysses.selectModel(model,**kw); u.setParams(p); return float(np.real(u.EtaB))
tests=[('2DME',0,1e11,3e11),('2DME',1,1e11,3e11),('2BE2F',0,1e11,3e11),('2BE3F',0,3e9,1e10),('2RESmix',0,1e6,1e6*(1+1e-8))]
worst=0
for k in ['II','V','VIII','I','IX']:
    c=allc[k]; sc,perm,conj,B,_=basis(c)
    for model,init,Ml,Mh in tests:
        ca,cs=h_matrix(c,B,conj,Mh,Ml); h0=np.column_stack([cs,ca])   # solar lighter
        e0=eta(model,h0,Ml,Mh,init)
        devs=[]
        for _ in range(3):
            P=np.diag(np.exp(1j*rng.uniform(0,2*np.pi,3))); S=np.diag(rng.choice([1,-1],2))
            devs.append(abs(eta(model,P@h0@S,Ml,Mh,init)/e0-1))
        worst=max(worst,max(devs))
        print("%-4s %-7s init%d: eta %+.4e   max relative change under rephasing %.1e"%(k,model,init,e0,max(devs)),flush=True)
print("\nWORST relative change over all tests: %.1e"%worst)
