from pts import *; from mydme import *; import ulysses
yt=MTAU/V; ym=MMU/V; Hc=1.66*np.sqrt(GSTAR)
ft=485e-10/(8e-3*yt**2/Hc); fm=1.7e-10/(8e-3*ym**2/Hc)
def uly(model,h,M1,M2,init):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u=ulysses.selectModel(model,which_param='manual',initial_abundance=init); u.setParams(p); return float(np.real(u.EtaB))
print("3-flavour limit (tau,mu rates x1e4) vs ULYSSES 2BE3F")
for K,x,Ml,init in [('VII',0.1,1e11,0),('II',1/3,2e11,0),('III',10,1e12,0)]:
    h,M1,M2=hM(K,x,Ml)
    e=solve(h,[M1,M2],init,gfac_tau=8e-3*ft*1e4,gfac_mu=8e-3*fm*1e4)
    print(K,x,"mine-3F-limit %+.4e  ULY 2BE3F %+.4e"%(e,uly('2BE3F',h,M1,M2,init)),flush=True)
print("II zero-init sign flip location, tau/mu rate scaled by s")
for x in [0.08,0.1,0.11,0.12,0.13,0.15]:
    h,M1,M2=hM('II',x,2e11)
    row=[solve(h,[M1,M2],0,gfac_tau=8e-3*ft*s,gfac_mu=8e-3*fm*s) for s in (0.6,1.0,1.5)]
    print("x=%.3f  s=0.6 %+.3e  s=1 %+.3e  s=1.5 %+.3e"%(x,*row),flush=True)
