import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
M,d=1e6,1e-8
for k in right:
    h,Ms=build_h(k,M,d,right[k]); e,_=eps_PU(h,Ms)
    # two-flavour: tau and the (e+mu) direction; eps_(e+mu)=eps_e+eps_mu, projector |h_e|^2+|h_mu|^2
    h2=np.zeros((3,2),complex); h2[0]=np.sqrt(abs(h[0])**2+abs(h[1])**2); h2[2]=abs(h[2])
    e2=np.zeros((2,3)); e2[:,0]=e[:,0]+e[:,1]; e2[:,2]=e[:,2]
    hu=np.zeros((3,2),complex); hu[0]=np.sqrt((abs(h)**2).sum(0)); eu=np.zeros((2,3)); eu[:,0]=e.sum(1)
    print("%-4s 3-flavour %+.2e   2-flavour(tau, e+mu) %+.2e   1-flavour %+.2e"%(k,solve(h,Ms),solve(h2,Ms,eps=e2),solve(hu,Ms,eps=eu)))
