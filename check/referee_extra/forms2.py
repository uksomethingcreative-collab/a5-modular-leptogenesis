"""A5 weight-2 triplets of Gamma(5) from Siegel-function log-derivatives D_a, projected with the paper's rho:
Y(tau) = sum_g rho(g)^{-1} v D_{a.gamma_g}(tau). Uses D_a(gamma tau) = (c tau+d)^2 D_{a gamma}(tau) (checked numerically)."""
from a5grp import *
NMAX=600
def D(a,tau):
    a1=(a[0]%5)/5; a2=(a[1]%5)/5
    q=np.exp(2j*pi*tau); qz=np.exp(2j*pi*(a1*tau+a2)); n=np.arange(0,NMAX)
    t1=(n+a1)*q**n*qz/(1-q**n*qz)
    if a1==0: t1[0]=0
    n1=n[1:]; t2=(n1-a1)*q**n1/qz/(1-q**n1/qz)
    return (a1*a1-a1+1/6)/2-np.sum(t1)-np.sum(t2)
# check transformation law
for gam in ([[0,-1],[1,0]],[[1,1],[0,1]],[[1,2],[1,3]]):
    (A,B),(C,Dd)=gam; t=0.13+1.1j; 
    for a in [(1,2),(2,0),(0,1)]:
        lhs=D(a,(A*t+B)/(C*t+Dd)); ag=(a[0]*A+a[1]*C, a[0]*B+a[1]*Dd)
        print("law",gam,a,"|lhs-(ct+d)^2 D_{a gam}| = %.1e"%abs(lhs-(C*t+Dd)**2*D(ag,t)))
Y2p_i=np.array([1,-0.558,-0.316])
S3p=[S for S in find3p() if np.allclose(S@Y2p_i,-Y2p_i,atol=3e-3)][0]
def elements(S,T):
    G=[(np.eye(3,dtype=complex),np.eye(2,dtype=int))]; fr=list(G)
    gens=[(S.astype(complex),np.array([[0,-1],[1,0]])),(T,np.array([[1,1],[0,1]]))]
    while fr:
        new=[]
        for R,M in fr:
            for Rg,Mg in gens:
                R2=R@Rg; M2=M@Mg
                if not any(np.allclose(R2,X) for X,_ in G): G.append((R2,M2)); new.append((R2,M2))
        fr=new
    return G
def Yvec(rS,rT,a,v,tau,G):
    Y=np.zeros(3,complex)
    for R,M in G:
        ag=(a[0]*M[0,0]+a[1]*M[1,0], a[0]*M[0,1]+a[1]*M[1,1])
        Y+=np.linalg.inv(R)@v*D(ag,tau)
    return Y
for name,rS,rT in (("3",S3,T3),("3'",S3p,T3p)):
    G=elements(rS,rT); print("rep",name,"group order",len(G))
    for a,v in (((0,1),np.array([1,0,0])),((1,0),np.array([0,1,0])),((1,1),np.array([1,1,1]))):
        yi=Yvec(rS,rT,a,v,1j,G)
        if np.max(abs(yi))<1e-8: print("  a",a,"zero projection"); continue
        print("  a",a,"Y(i)=",show(yi)," rho(S)Y(i)+Y(i) resid %.1e"%(np.max(abs(rS@yi+yi))/np.max(abs(yi))))
        for t,lab in ((0.7+0.1j,"7/10+i/10"),(4+1j,"4+i")):
            print("     Y(%s) ="%lab,show(Yvec(rS,rT,a,v,t,G)))
