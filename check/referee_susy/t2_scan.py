from common import *
import json, ulysses.etab2BE2F as m2
from numba import jit
from susy_uls import run
orig=m2.fast_RHS
@jit
def fixed_RHS(y0,eps1tt,eps1mm,eps1ee,eps1tm,eps1te,eps1me,eps2tt,eps2mm,eps2ee,eps2tm,eps2te,eps2me,d1,d2,w1,w2,n1eq,n2eq,C):
    N1, N2, Ntt, Nbb = y0
    c1t,c1m,c1e,c2t,c2m,c2e = C
    rhs1=-d1*(N1-n1eq); rhs2=-d2*(N2-n2eq)
    rhs3=eps1tt*d1*(N1-n1eq)+eps2tt*d2*(N2-n2eq)-w1*(c1t*np.conjugate(c1t))*Ntt-w2*(c2t*np.conjugate(c2t))*Ntt
    rhs4=(eps1mm+eps1ee)*d1*(N1-n1eq)+(eps2mm+eps2ee)*d2*(N2-n2eq)-w1*(c1m*np.conjugate(c1m)+c1e*np.conjugate(c1e))*Nbb-w2*(c2m*np.conjugate(c2m)+c2e*np.conjugate(c2e))*Nbb
    return [rhs1,rhs2,rhs3,rhs4]
if __name__=="__main__":
    J=json.load(open(R+'/susy/a5_susy_scan.json'))
    pts=[('II',0.3),('II',0.7),('VIII',0.1),('IX',0.7),('III',2),('VII',0.3),('III',0.3)]
    M1s=[1e10,3e10,1e11,3e11,1e12]
    def K(h,Ma,Mb,susy,tb):
        sb=np.sin(np.arctan(tb)) if susy else 1
        mstar=(0.5*1e-12*(1.58/1.08)*sb**2) if susy else 1e-12
        hh=h/sb; v=174*sb
        return [ (hh.conj().T@hh)[i,i].real*v**2/M/mstar for i,M in [(0,Ma),(1,Mb)]]
    for k,x in pts:
        print("=== case",k,"x=",x)
        for M1 in M1s:
            h,Ma,Mb=build_h(k,x,M1)
            m2.fast_RHS=orig
            sm,_=run(h,Ma,Mb,susy=False,model='2BE2F'); s5,md5=run(h,Ma,Mb,susy=True,tanb=5); s30,md30=run(h,Ma,Mb,susy=True,tanb=30)
            m2.fast_RHS=fixed_RHS
            smf,_=run(h,Ma,Mb,susy=False,model='2BE2F'); s5f,_=run(h,Ma,Mb,susy=True,tanb=5); s30f,_=run(h,Ma,Mb,susy=True,tanb=30)
            sm3,_=run(h,Ma,Mb,susy=False,model='2BE3F')
            js=J[k]['%g|%g'%(x,M1)]
            print("M1=%.0e  SM %+.2e (json %+.2e) fix %+.2e 3F %+.2e | tb5[%s] %+.2e (json %+.2e) fix %+.2e | tb30[%s] %+.2e fix %+.2e | K1,K2 SM %.0f,%.0f tb5 %.0f,%.0f"%(
              M1,sm,js['SM'],smf,sm3,md5,s5,js['S5'],s5f,md30,s30,s30f,*K(h,Ma,Mb,False,0),*K(h,Ma,Mb,True,5)))
