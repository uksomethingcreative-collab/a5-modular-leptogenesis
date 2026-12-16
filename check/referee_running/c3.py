import numpy as np
from scipy.integrate import solve_ivp
k=1/(16*np.pi**2)
# SM inputs at MZ (MSbar): gauge (GUT norm g1), Yukawas from running masses at MZ
MZ=91.19; v=246.22
g1=np.sqrt(5/3)*0.3574; g2=0.6517; g3=1.2177
mt,mb,mtau=168.3,2.86,1.746     # running masses at MZ (approx, e.g. Xing-Zhang-Zhou 2008/2012)
yt,yb,ytau=[np.sqrt(2)*x/v for x in (mt,mb,mtau)]
print("SM at MZ: yt %.3f yb %.4f ytau %.5f"%(yt,yb,ytau))
def sm(t,y):
    g1,g2,g3,yt,yb,yta=y; T=3*yt**2+3*yb**2+yta**2
    return k*np.array([41/10*g1**3,-19/6*g2**3,-7*g3**3,
      yt*(1.5*yt**2-1.5*yb**2+T-17/20*g1**2-9/4*g2**2-8*g3**2),
      yb*(1.5*yb**2-1.5*yt**2+T-1/4*g1**2-9/4*g2**2-8*g3**2),
      yta*(1.5*yta**2+T-9/4*g1**2-9/4*g2**2)])
def mssm(t,y):
    g1,g2,g3,yt,yb,yta=y
    return k*np.array([33/5*g1**3,1*g2**3,-3*g3**3,
      yt*(6*yt**2+yb**2-16/3*g3**2-3*g2**2-13/15*g1**2),
      yb*(6*yb**2+yt**2+yta**2-16/3*g3**2-3*g2**2-7/15*g1**2),
      yta*(4*yta**2+3*yb**2-3*g2**2-9/5*g1**2)])
MS=1e3
s=solve_ivp(sm,[0,np.log(MS/MZ)],[g1,g2,g3,yt,yb,ytau],rtol=1e-10,atol=1e-12)
y0=s.y[:,-1]; print("SM at 1 TeV: g",np.round(y0[:3],4)," yt %.3f yb %.4f ytau %.5f"%tuple(y0[3:]))
def eps_run(tb,Lam,dtau=0.0,db=0.0):
    sb,cb=tb/np.sqrt(1+tb**2),1/np.sqrt(1+tb**2)
    init=[y0[0],y0[1],y0[2],y0[3]/sb,y0[4]/cb/(1+db),y0[5]/cb/(1+dtau)]
    L=np.log(Lam/MS)
    f=lambda t,y: np.append(mssm(t,y[:6]),k*y[5]**2)
    r=solve_ivp(f,[0,L],init+[0.0],rtol=1e-10,atol=1e-14,dense_output=True)
    return r.y[6,-1], init[5], r.y[5,-1], r.y[3,-1], r.y[4,-1]
for tb in [10,30,50]:
    for Lam in [1e11,2e16]:
        e,yi,yf,ytf,ybf=eps_run(tb,Lam)
        econst=(0.0100*np.sqrt(1+tb**2))**2*np.log(Lam/MS)*k
        print("tb %d Lam %.0e: ytau(1TeV)=%.3f -> %.3f ; yt->%.2f yb->%.2f ; eps_run=%.4f eps_note=%.4f ratio=%.2f"%(tb,Lam,yi,yf,ytf,ybf,e,econst,e/econst))
print("\nthreshold corrections Delta_tau, Delta_b at tb=50, Lam=2e16:")
for dt in [-0.05,0.0,0.05]:
    for db in [-0.3,0.0,0.3]:
        e=eps_run(50,2e16,dt,db)[0]; print(" dtau %+.2f db %+.2f eps=%.4f"%(dt,db,e))
