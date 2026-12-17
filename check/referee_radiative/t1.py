import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','radiative'))
from mine import *
import radiative_resonant as RR
for k in order:
    h0=h0_of(k,1e6)
    # theirs
    h,M=RR.run(h0,1e6,'MSSM',30); m,V=RR.takagi(M); i=np.argsort(m); m=m[i]; V=V[:,i]; eT=RR.eta_res(h@V,m[0],m[1])
    # mine
    hM,dl=rge_simple(h0,1e6,'MSSM',30); Ms,ev,R=takagi2(dl,1e6); hm=hM@R
    eU=RR.eta_res(hm,Ms[0],Ms[1])
    eM,parts,eps,K,P=solve(hm,Ms[0],Ms[1],ev[1]-ev[0],ret_parts=True)
    A=np.conj(hm.T)@hm; G=A[0,0].real/(8*np.pi)
    print("%-4s theirs %+.3e | myRGE+ULY %+.3e | myRGE+mySolver %+.3e | d/(G/M) %.2f | eta_a(e,mu,tau) %s | sum eps_1 %+.2e eps_e/sum %+.2f K %s"%(
        k,eT,eU,eM,(ev[1]-ev[0])/1e6/G,np.array2string(parts*1e9,precision=2),eps[0].sum(),eps[0,0]/eps[0].sum(),np.round(K,1)))
