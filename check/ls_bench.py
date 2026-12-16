from uly import *
# LS CSD(3): columns (0,1,1) and (1,3,1); light-mass m_a ~ 26.57 meV? use King's benchmark m_a=26.57, m_s=2.684 meV, eta=±2pi/3
ma,ms=26.57e-12,2.684e-12   # GeV
for sgn in [+1,-1]:
    eta=sgn*2*pi/3
    for Matm,Msol in [(1e10,1e12),(1e11,1e13)]:
        a=1j*np.sqrt(ma*Matm)/v*np.array([0,1,1]); b=1j*np.exp(1j*eta/2)*np.sqrt(ms*Msol)/v*np.array([1,3,1])
        h=np.stack([a,b],1)   # in "U d U^T" form: m = -v^2 h M^-1 h^T = ma*(011)(011)^T + ms e^{i eta} (131)(131)^T
        dd=uly_delta(h,[Matm,Msol])
        r=[run(h,Matm,Msol,mod,init)[0] for mod in ['2DME','2BE2F'] for init in [0,1]]
        print(f"eta={sgn:+d}*2pi/3 Matm={Matm:.0e} Msol={Msol:.0e}  ULYSSES-convention delta={dd['delta_deg']:.1f} s12={dd['s12']:.3f} s13={dd['s13']:.4f} s23={dd['s23']:.3f}  EtaB[2DME0,2DME1,2BE0,2BE1]=",['%.3e'%x for x in r])
