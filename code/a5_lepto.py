import numpy as np, itertools, warnings, time, sys
warnings.filterwarnings("ignore")
import ulysses
from a5_cases import cases, Ul, mnu
v=174.0; pi=np.pi
def angles(m):   # ULYSSES convention m = U d U^T ; PDG U
    w,U=np.linalg.eigh(m@m.conj().T)
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2); s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    c12,c23=np.sqrt(1-s12**2),np.sqrt(1-s23**2)
    J=np.imag(U[1,2]*U[0,1]*np.conj(U[1,1])*np.conj(U[0,2]))
    sd=J/(c12*s12*c23*s23*c13**2*s13)
    cd=-(abs(U[2,0])**2-(s12*s23)**2-(c12*c23*s13)**2)/(2*s12*s23*c12*c23*s13)
    return s12**2,s13**2,s23**2,np.degrees(np.arctan2(sd,cd))%360,np.sqrt(np.abs(w))
def basis(c):
    """find B = P U_l^dagger (P any permutation) and conjugation so that the angles match the paper and delta_ULYSSES = delta_paper"""
    m,Ya,Ys=mnu(c,False); p=c['pred']; best=None
    for perm in itertools.permutations(range(3)):
        for conj in [False,True]:
            B=np.eye(3)[list(perm)]@Ul[c['L']].conj().T
            mm=B@m@B.T; mm=mm.conj() if conj else mm
            s12,s13,s23,d,w=angles(mm)
            dd=min(abs(d-p['d']*180),360-abs(d-p['d']*180))
            sc=((s12-p['s12'])/0.003)**2+((s13-p['s13'])/0.0003)**2+((s23-p['s23'])/0.003)**2+(dd/3)**2
            if best is None or sc<best[0]: best=(sc,perm,conj,B,(s12,s13,s23,d,w))
    return best
def h_matrix(c,B,conj,Matm,Msol):
    m,Ya,Ys=mnu(c,False)
    a=B@np.array(c['Ya'],complex); s=B@np.array(c['Ys'],complex)
    ms=c['r']*c['ma']
    ya=np.sqrt(c['ma']*1e-12*Matm)/v; ys=np.sqrt(ms*1e-12*Msol)/v     # m in meV -> GeV
    col_a=1j*ya*a; col_s=1j*ys*np.exp(1j*pi*c['eta']/2)*s
    if conj: col_a=(1j*ya*a.conj()); col_s=1j*ys*np.exp(-1j*pi*c['eta']/2)*s.conj()
    return col_a,col_s
def etaB(model,c,B,conj,Matm,Msol):
    ca,cs=h_matrix(c,B,conj,Matm,Msol)
    if Matm<=Msol: cols,M1,M2=(ca,cs),Matm,Msol
    else: cols,M1,M2=(cs,ca),Msol,Matm
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3):
            p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u=ulysses.selectModel(model,which_param='manual'); u.setParams(p)
    return u.EtaB, h
if __name__=="__main__":
    for k,c in cases.items():
        sc,perm,conj,B,(s12,s13,s23,d,w)=basis(c)
        ca,cs=h_matrix(c,B,conj,1e11,1e11)
        # check light masses/angles from the h actually fed to ULYSSES
        h=np.zeros((3,3),complex); h[:,0]=ca; h[:,1]=cs
        mm=-v**2*h@np.diag([1e-11,1e-11,0])@h.T*1e12
        s12b,s13b,s23b,db,wb=angles(mm)
        cosang=abs(np.vdot(ca,cs))/np.linalg.norm(ca)/np.linalg.norm(cs)
        mbb=abs(mm[0,0])
        print("%-4s perm %s conj %s score %.2f | fed-h: s12 %.4f s13 %.5f s23 %.3f d %.1f (paper %.1f) m2,m3 %.2f %.2f Sum %.1f mbb %.2f (paper %.2f) | |cos(col angle)| %.3f"%(
            k,perm,conj,sc,s12b,s13b,s23b,db,c['pred']['d']*180,wb[1],wb[2],wb.sum(),mbb,c['pred']['mbb'],cosang))
