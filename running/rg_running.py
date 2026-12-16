"""One-loop running of the light-neutrino mass operator kappa below the seesaw scale (Antusch et al.,
hep-ph/0108005, hep-ph/0305273):  16 pi^2 dk/dt = C [(Ye^+ Ye)^T k + k (Ye^+ Ye)] + alpha k,
C = -3/2 (SM), +1 (MSSM). alpha only rescales all masses and does not change angles or delta.
In the charged-lepton-diagonal basis only y_tau matters (y_mu^2/y_tau^2 ~ 0.0035):
   k_ij(low) = k_ij(high) * exp(-C (y_i^2 + y_j^2) * dt / 16pi^2).
Treatment: the paper's predictions are taken to hold at the high scale Lambda; we compute low-scale angles.
y_tau is held constant: SM 0.0100; MSSM y_tau = 0.0100*sqrt(1+tan^2 b) (+-20% systematic: y_tau grows
mildly with scale at large tan b). SM running from M_Z to M_SUSY = 1 TeV is negligible and included as SM.
Lambda = 1e11 GeV (typical seesaw scale here) or 2e16 GeV (GUT scale, upper bound: above the seesaw the
tau-Yukawa effect on m_nu has the same coefficient at leading order; neutrino-Yukawa threshold effects not included)."""
import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','code'))
from a5_cases import cases, mnu
from a5_cases_extra import cases_extra
from a5_lepto import basis, angles
allc=dict(cases); allc.update(cases_extra)
order=['I','II','III','IV','V','VI','VII','VIII','IX']
MZ,MS=91.19,1e3; yt_sm=0.0100
def run_m(m,eps_tau):
    J=np.diag([1.0,1.0,np.exp(-eps_tau)])
    return J@m@J
def eps(model,tanb,Lam):
    if model=='SM': return -1.5*yt_sm**2*np.log(Lam/MZ)/(16*np.pi**2)
    y=yt_sm*np.sqrt(1+tanb**2)
    return 1.0*y**2*np.log(Lam/MS)/(16*np.pi**2) + (-1.5*yt_sm**2*np.log(MS/MZ)/(16*np.pi**2))
JUNO=(0.3036,0.0064)
if __name__=="__main__":
    scen=[('SM',0,1e11),('MSSM',10,1e11),('MSSM',30,1e11),('MSSM',50,1e11),('MSSM',10,2e16),('MSSM',30,2e16),('MSSM',50,2e16)]
    print("s12 at low scale (shift from no-running value); JUNO 0.3036 +- 0.0064\n")
    print("case  none   "+"  ".join("%s%s %s"%(s[0][:2],("" if s[0]=='SM' else "%d"%s[1]),"%.0e"%s[2]) for s in scen))
    res={}
    for k in order:
        c=allc[k]; sc,perm,conj,B,_=basis(c)
        m,_,_=mnu(c,False); mm=B@m@B.T; mm=mm.conj() if conj else mm
        base=angles(mm)
        row=[]
        for s in scen:
            e=eps(*s); a=angles(run_m(mm,e)); row.append(a)
        res[k]=(base,row)
        print("%-4s %.4f "%(k,base[0])+" ".join("%.4f(%+.4f)"%(a[0],a[0]-base[0]) for a in row))
    print("\nshifts in s23 and delta (deg) for MSSM tanb=30 and 50, Lambda=1e11 / 2e16:")
    for k in order:
        base,row=res[k]
        print("%-4s s23 %.3f  d %.1f | "%(k,base[2],base[3])+" | ".join("%s: ds23 %+.4f dd %+.2f"%(lab,row[i][2]-base[2],((row[i][3]-base[3]+180)%360)-180) for i,lab in [(2,'30/1e11'),(3,'50/1e11'),(5,'30/GUT'),(6,'50/GUT')]))
    print("\nepsilon_tau values:",[("%s%s %.0e"%(s[0],s[1],s[2]),round(eps(*s),5)) for s in scen])
