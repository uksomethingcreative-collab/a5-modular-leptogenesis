import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from mysolver import *
right={'I':'atm','II':'sol','III':'atm','IV':'atm','V':'sol','VI':'sol','VII':'sol','VIII':'sol','IX':'atm'}
print("Gamma/M (lighter, heavier) for right ordering")
for k in right:
    s="%-4s"%k
    for M in [1e3,1e4,1e6,1e8]:
        h,Ms=build_h(k,M,1e-8,right[k]); _,g=eps_PU(h,Ms); s+="  M=%.0e: %.1e %.1e"%(M,*g)
    print(s)
def eps_alt(h,Ms):
    # regulator with (Mi Gi - Mj Gj)^2 (Anisimov-Broncano-Plumacher-type), for comparison only
    hh=h.conj().T@h; G=np.real(np.diag(hh))*Ms/(8*np.pi); e=np.zeros((2,3))
    for i in range(2):
        j=1-i; Mi,Mj=Ms[i],Ms[j]
        num=np.imag(h[:,i].conj()*h[:,j]*hh[i,j]+(Mi/Mj)*h[:,i].conj()*h[:,j]*hh[j,i])/np.real(hh[i,i]*hh[j,j])
        dm2=(Mi-Mj)*(Mi+Mj); e[i]=num*dm2*Mi*G[j]/(dm2**2+(Mi*G[i]-Mj*G[j])**2)
    return e
print("\nRegulator dependence at M=1e6 GeV (eta_B, no spectators)")
for k in ['I','II','IX','VIII']:
  for d in [1e-9,1e-10,1e-11,1e-12,1e-13,1e-14]:
    h,Ms=build_h(k,1e6,d,right[k]); _,g=eps_PU(h,Ms)
    a=solve(h,Ms); b=solve(h,Ms,osc=True); c=solve(h,Ms,eps=eps_alt(h,Ms))
    print("%-4s d=%.0e d/(Gamma/M)=%.1e  PU-mix %.2e  mix+osc %.2e  alt-reg %.2e"%(k,d,d/g.mean(),a,b,c),flush=True)
