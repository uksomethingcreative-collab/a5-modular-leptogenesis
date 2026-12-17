import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','radiative'))
from mine import *
import radiative_resonant as RR
print("T2: y_tau -> 0, MSSM cM=2, M0=1e6")
for k in ['I','II','VI','VIII','IX']:
    h0=h0_of(k,1e6)
    res=[]
    for yt in [0.0,1e-3,0.0100*np.sqrt(1+10**2),0.0100*np.sqrt(1+30**2)]:
        hM,dl=rge_simple(h0,1e6,'MSSM',None,yt=yt); Ms,ev,R=takagi2(dl,1e6); hm=hM@R
        e,parts,eps,K,P=solve(hm,Ms[0],Ms[1],ev[1]-ev[0],ret_parts=True)
        A=np.conj(hm.T)@hm
        res.append("yt=%.3f: eta %+.2e max|eps_ia| %.1e ReA12/A11 %+.1e"%(yt,e,abs(eps).max(),A[0,1].real/A[0,0].real))
    print(k," | ".join(res))
# their own takagi with yt=0 (M0*1+delta)
h0=h0_of('I',1e6); hM,dl=rge_simple(h0,1e6,'MSSM',None,yt=0.0)
M=1e6*np.eye(2)+dl; m,V=RR.takagi(M.astype(complex)); i=np.argsort(m); m=m[i]; V=V[:,i]
print("their takagi, yt=0, case I: eta",RR.eta_res(hM@V,m[0],m[1]))
