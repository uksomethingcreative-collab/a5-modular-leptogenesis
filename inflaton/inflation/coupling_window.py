"""Main line: can the wide-hill inflaton reheat above 1.4e10 GeV (case VIII thermal leptogenesis, SM) through an ordinary coupling,
without spoiling the flat hill? Perturbative reheating, T_RH = (90/(pi^2 g*))^(1/4) sqrt(Gamma M_Pl).
 Channel A: Yukawa to heavy neutrinos, (y/2) phi N N, Gamma = y^2 m/(8 pi)  [needs M1 < m/2].
 Channel B: trilinear to the Higgs, mu phi |H|^2, Gamma = mu^2/(8 pi m) (4 real d.o.f. ~ same order).
Upper limit: the one-loop (Coleman-Weinberg) correction during inflation must stay below 1% of V0, with the field at phi ~ mu_hill:
 A: (y phi)^4/(64 pi^2) ln(...) < 0.01 V0 ;  B: (mu phi)^2/(64 pi^2) ln(...) < 0.01 V0  (log taken as ~10).
Model points: the best-n_s steep hill and a moderate p = 6 hill."""
import numpy as np
from reheat_link import solve_hill, Nstar
MPL=2.435e18; TNEED=1.4e10; G=106.75; c=(90/(np.pi**2*G))**0.25
Gneed=(TNEED/c)**2/MPL
for p,mu,T in [(6,30,1e12),(64,364,1e12)]:
    at,reh,mass=solve_hill(p,mu); N,ns,r,V0,E=Nstar(at,reh,T); m=mass(V0)*MPL; phi=mu*MPL; V0G=V0*MPL**4
    yA=np.sqrt(8*np.pi*Gneed/m); yAmax=(0.01*64*np.pi**2*V0G/10)**0.25/phi
    muB=np.sqrt(8*np.pi*Gneed*m); muBmax=np.sqrt(0.01*64*np.pi**2*V0G/10)/phi
    print("hill p=%d mu=%g M_Pl: m_phi %.2e GeV, V0^1/4 %.1e GeV, n_s %.4f, r %.3f"%(p,mu,m,V0G**0.25,ns,r))
    print("   needs Gamma >= %.0f GeV for T_RH >= 1.4e10 GeV"%Gneed)
    print("   A (phi -> N N): y >= %.1e ; flatness needs y <= %.1e  -> window %s"%(yA,yAmax,'OPEN' if yA<yAmax else 'CLOSED'))
    print("   B (phi -> H H): mu >= %.1e GeV ; flatness needs mu <= %.1e GeV -> window %s"%(muB,muBmax,'OPEN' if muB<muBmax else 'CLOSED'))
    for TT in (1e12,1e14):
        print("   for T_RH = %.0e GeV: A needs y = %.1e, B needs mu = %.1e GeV"%(TT,np.sqrt(8*np.pi*((TT/c)**2/MPL)/m),np.sqrt(8*np.pi*((TT/c)**2/MPL)*m)))
