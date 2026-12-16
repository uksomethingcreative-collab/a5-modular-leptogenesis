import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
M,d=1e6,1e-8
print("case  eps_tot(N1+N2, e,mu,tau summed)  eps_e/eps_tot  K_e K_mu K_tau (sum over N)  eta(e,mu,tau)  eta_tot  |eta_e|/|eta_mu+eta_tau|  unflavoured-sign  ImHH12^2*sgn(dM)")
for k in right:
    h,Ms=build_h(k,M,d,right[k])
    e,_=eps_PU(h,Ms); hh=h.conj().T@h
    Ka=(np.abs(h)**2*v**2/Ms[None,:]/mstar).sum(1)
    et,fl,_=solve(h,Ms,ret_flav=True)
    # unflavoured: one flavour = sum
    etot=e.sum(1)  # per N
    hu=np.zeros((3,2),complex); hu[0]=np.sqrt(np.real(np.diag(hh)))  # projector 1 onto e
    epsu=np.zeros((2,3)); epsu[:,0]=etot
    eu=solve(hu,Ms,eps=epsu)
    print("%-4s %+.2e  %+.2f   %5.1f %5.1f %5.1f  [%+.2e %+.2e %+.2e] %+.2e  %.2f  %s  %s"%(k,e.sum(),e[:,0].sum()/e.sum(),*Ka,*fl,et,abs(fl[0])/abs(fl[1]+fl[2]),"+" if eu>0 else "-", "+" if -np.imag(hh[0,1]**2)*np.sign(Ms[1]-Ms[0])>0 else "-"),flush=True)
