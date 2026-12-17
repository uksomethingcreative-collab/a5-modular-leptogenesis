"""Cross-check of the leading-order solution in radiative_resonant.py: integrate h and delta = M - M0*1 (not M itself,
to avoid losing ~13 digits) with a tight ODE solver, full first-order RGE including the M-dependence of dM/dt."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from radiative_resonant import allc, basis, h_matrix, run, takagi, eta_res, LAM
from scipy.integrate import solve_ivp
def run_ode(h0,M0,model,tanb):
    cM,C=(1.0,-1.5) if model=='SM' else (2.0,1.0); yt=0.0100*(1.0 if model=='SM' else np.sqrt(1+tanb**2)); P=np.diag([0,0,1.0])
    sc=abs(h0).max(); 
    def f(t,y):
        h=(y[:6]+1j*y[6:12]).reshape(3,2)*sc; dl=(y[12:16]+1j*y[16:20]).reshape(2,2)
        M=M0*np.eye(2)+dl*M0*1e-12; A=np.conj(h.T)@h
        dM=cM*(A.conj()@M+M@A)/(16*np.pi**2)/(M0*1e-12)
        dh=C*yt**2*(P@h)/(16*np.pi**2)/sc
        return np.concatenate([dh.real.ravel(),dh.imag.ravel(),dM.real.ravel(),dM.imag.ravel()])
    y0=np.concatenate([(h0/sc).real.ravel(),(h0/sc).imag.ravel(),np.zeros(8)])
    s=solve_ivp(f,[np.log(LAM),np.log(M0)],y0,rtol=1e-11,atol=1e-14,method='DOP853'); y=s.y[:,-1]
    return (y[:6]+1j*y[6:12]).reshape(3,2)*sc, M0*np.eye(2)+(y[12:16]+1j*y[16:20]).reshape(2,2)*M0*1e-12
for k in ['I','II','VI','VIII']:
    c=allc[k]; sc_,perm,conj,B,_=basis(c); ca,cs=h_matrix(c,B,conj,1e6,1e6); h0=np.column_stack([ca,cs])
    out=[]
    for f_ in (run,run_ode):
        h,M=f_(h0,1e6,'MSSM',30); m,V=takagi(M); i=np.argsort(m); m=m[i]; V=V[:,i]
        out.append((eta_res(h@V,m[0],m[1]),(m[1]-m[0])/m[0]))
    print("%-4s MSSM30 M0=1e6: leading-order eta %+.3e d %.3e | ODE eta %+.3e d %.3e"%(k,out[0][0],out[0][1],out[1][0],out[1][1]))
