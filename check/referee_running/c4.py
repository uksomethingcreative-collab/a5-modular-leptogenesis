from common import *
from a5_lepto import h_matrix
k=1/(16*np.pi**2)
print("case M(both)  max|h_ij|  max eig(h h^dag)  eps_nu=maxeig*ln(2e16/M)/16pi^2 (MSSM coeff 1); v=174 (SM). MSSM: x 1/sin^2b ~1")
for kk in ['I','II','IV','V','VIII']:
    c=allc[kk]; sc,perm,conj,B,_=basis(c)
    for Ma,Ms in [(1e11,1e11),(1e12,1e12),(1e11,1e12),(1e12,1e11),(3e12,3e12)]:
        ca,cs=h_matrix(c,B,conj,Ma,Ms); h=np.column_stack([ca,cs])
        hh=h@h.conj().T; w=np.linalg.eigvalsh(hh)
        epsn=w.max()*np.log(2e16/min(Ma,Ms))*k
        print("%-4s Ma %.0e Ms %.0e  max|h| %.4f  maxeig %.2e  eps_nu<=%.1e  hh_tt %.1e hh_offdiag max %.1e"%(kk,Ma,Ms,abs(h).max(),w.max(),epsn,hh[2,2].real,abs(hh-np.diag(np.diag(hh))).max()))
