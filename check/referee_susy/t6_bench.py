from common import *
from susy_uls import patch
v=174.; eta=2*np.pi/3; ma,mb=0.0265,0.00268
M1,M2=1e11,1e13
hb=np.zeros((3,3),complex); hb[:,0]=1j*np.sqrt(ma*1e-9*M1)/v*np.array([0,1,1]); hb[:,1]=1j*np.sqrt(mb*1e-9*M2)/v*np.exp(1j*eta/2)*np.array([1,3,1])
def go(h,eps=False,mstar=1e-12,nf=0.013,vev=174.,model='2BE2F'):
    u=ulysses.selectModel(model,which_param='manual',mstar=mstar,normfact=nf,vev=vev)
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u.setParams(p); patch(u,eps); return u.EtaB.real, u.k1.real
sb=np.sin(np.arctan(5.))
s,K=go(hb); print("SM eta %.3e K1 %.1f"%(s,K))
a,_=go(hb,eps=True); print("eps only: ratio %.3f"%(a/s))
b,Kb=go(hb/sb,eps=True,vev=174*sb); print("+h/sb, v_u: ratio %.3f"%(b/s))
c,Kc=go(hb/sb,eps=True,vev=174*sb,mstar=1e-12*(1.58/1.08)*sb**2); print("+m* g*,sin2b (no halving): ratio %.3f K1=%.1f"%(c/s,Kc))
d,Kd=go(hb/sb,eps=True,vev=174*sb,mstar=0.5e-12*(1.58/1.08)*sb**2); print("+washout doubling: ratio %.3f K1=%.1f"%(d/s,Kd))
nf=0.013*((8/23)/(28/79))*(106.75/228.75)*2
e,_=go(hb/sb,eps=True,vev=174*sb,mstar=0.5e-12*(1.58/1.08)*sb**2,nf=nf); print("full patch: ratio %.3f"%(e/s))
f,_=go(hb/sb,eps=True,vev=174*sb,mstar=0.5e-12*1.58*sb**2,nf=nf); print("full patch with m*_MSSM literally 1.58e-3 sin2b (not 1.463): ratio %.3f"%(f/s))
# SM ULYSSES with m*=1.08e-3 for reference
g,_=go(hb,mstar=1.08e-12); print("SM with m*=1.08e-3: eta ratio to default %.3f"%(g/s))
# kappa slope
for KK in [20,30,40]:
    pass
# Analytic: eta ~ eps*species*dil*asph * kappa(K), kappa~K^-p ; extract p from SM by scaling mstar
s2,_=go(hb,mstar=0.5e-12); p=-np.log(s2/s)/np.log(2); print("effective kappa slope p=%.3f"%p)
Kr=2*(1.08/1.58)/sb**2
print("analytic ratio = 2(eps) x 2(N~) x %.3f(g* dilution) x %.3f(a_sph) x Kratio^-p, Kratio=%.3f -> %.3f"%(106.75/228.75,(8/23)/(28/79),2/(1.58/1.08)/sb**2, 4*(106.75/228.75)*(8/23)/(28/79)*(2/(1.58/1.08)/sb**2)**(-p)))
# flavour projections
for k,x in [('II',0.3),('VIII',0.1),('IX',0.7),('III',2),('VII',0.3)]:
    h,Ma,Mb=build_h(k,x,1e11); hh=h.conj().T@h
    P=np.abs(h[:,0])**2/hh[0,0].real; K1=hh[0,0].real*174**2/Ma/1e-12
    print(k,x,"K1 %.1f  P_e,mu,tau=%s  K1alpha(SM)=%s"%(K1,np.round(P,3),np.round(K1*P,1)))
