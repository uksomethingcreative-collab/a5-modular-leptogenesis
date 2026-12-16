from common import *
pi=np.pi
def run(m,eps): J=np.diag([1,1,np.exp(-eps)]); return J@m@J
for kk in ['I','II','V','VIII']:
    c=dict(allc[kk]); sc,perm,conj,B,_=basis(c)
    res=[]
    for eta in np.linspace(0,2,401):
        for r in np.linspace(0.02,3,300):
            c['eta']=eta; c['r']=r
            m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
            for e in [0.0,0.0485]:
                s12,s13,s23,_,ms=myangles(run(mm,e))
                R=(ms[1]**2)/(ms[2]**2-ms[0]**2)
                if 0.0204<=s13<=0.0239 and abs(R-0.0296)<=0.0025: res.append((e,s12,s13,s23))
    res=np.array(res)
    for e in [0.0,0.0485]:
        sub=res[res[:,0]==e]
        if len(sub)==0: print(kk,e,"no points"); continue
        print("%-4s eps=%.4f  N=%d  s12 range %.4f-%.4f  s13 range %.4f-%.4f  s23 %.3f-%.3f"%(kk,e,len(sub),sub[:,1].min(),sub[:,1].max(),sub[:,2].min(),sub[:,2].max(),sub[:,3].min(),sub[:,3].max()))
    # null vector check
    m,_,_=mnu(allc[kk],False); mm=B@m@B.T; mm=mm.conj() if conj else mm
    w,U=np.linalg.eigh(mm@mm.conj().T); n=U[:,0]; print("   |U_e1|^2 high=%.5f, low(eps=0.0485)=%.5f"%(abs(n[0])**2, abs((np.diag([1,1,np.exp(0.0485)])@n)[0])**2/np.linalg.norm(np.diag([1,1,np.exp(0.0485)])@n)**2))
