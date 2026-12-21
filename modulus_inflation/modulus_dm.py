"""Feasibility: the flavour modulus at tau = omega as dark matter.
1. Lifetime. At exactly omega the modulus carries residual Z3 charge, so it cannot decay into residual-neutral final states
   (gamma gamma, e+ e-, any same-flavour pair) at any order while the symmetry is exact. It can decay into flavour-changing pairs
   of charged-lepton mass eigenstates (which carry different residual charges), with coupling g_ij ~ kappa * max(m_i, m_j)/M_Pl
   (from the tau-derivative of the charged-lepton Yukawa forms, kappa = O(1)), or into flavour-changing neutrino pairs with
   g ~ kappa * m_nu/M_Pl. Two-body rate Gamma = g^2 m_phi/(8 pi).
   Bounds: must outlive the universe (4.4e17 s); visible leptonic decays need tau >~ 1e26 s.
2. Production by misalignment. A field displaced by phi0 that starts oscillating at 3H = m gives
   Omega h^2 = 2.744e8 GeV^-1 * m * (m phi0^2/2) / s(T_osc). We find the phi0 needed for Omega h^2 = 0.12, and compare with what
   inflation gives: at a fixed point the classical displacement is zero (linear terms are forbidden), so only quantum fluctuations,
   phi_rms = sqrt(3/(8 pi^2)) H^2/m_eff with m_eff^2 = m^2 + c H^2 (Hubble-induced mass, c model-dependent), H = 4.7e13 GeV (wide hill)."""
import numpy as np
MPL=2.435e18; MPLnr=1.22e19; SEC=6.582e-25
me,mmu,mtau,mnu=0.000511,0.10566,1.777,0.05e-9
def gamma(m,g): return g**2*m/(8*np.pi)
print("1. LIFETIME (kappa = 1; scales as 1/kappa^2)")
for m in (1e-6,1e-3,0.05,0.2,1.0,5.0):
    ch=[('nu_i nu_j',mnu,0.0)]
    if m>me+mmu: ch.append(('mu e',mmu,me+mmu))
    if m>mtau+mmu: ch.append(('tau mu',mtau,mtau+mmu))
    G=sum(gamma(m,mx/MPL) for _,mx,th in ch)
    print("  m_phi = %-7g GeV  channels: %-24s lifetime %.1e s  %s"%(m,', '.join(c[0] for c in ch),SEC/G,
          'stable on cosmic timescales' if SEC/G>1e26 else ('outlives universe but visible-decay bounds bite' if SEC/G>4.4e17 else 'TOO SHORT')))
print("  -> viable only below the mu-e threshold, m_phi < m_mu + m_e = %.1f MeV (decays then only to flavour-changing neutrino pairs)"%((mmu+me)*1e3))
print("\n2. PRODUCTION (misalignment)")
H=4.7e13
def omega(m,phi0,g=106.75):
    Tosc=np.sqrt(m*MPLnr/(3*1.66*np.sqrt(g))); s=2*np.pi**2/45*g*Tosc**3
    return 2.744e8*m*(0.5*m*phi0**2)/s
for m in (1e-6,1e-3,0.05,0.1):
    need=np.sqrt(0.12/omega(m,1.0))
    c0=np.sqrt(3/(8*np.pi**2))*H**2/m
    cs=[(c,np.sqrt(3/(8*np.pi**2))*H**2/np.sqrt(m**2+c*H**2)) for c in (0.01,0.1,1)]
    print("  m = %-6g GeV: phi0 needed %.1e GeV (%.1e M_Pl);  fluctuations give %.1e GeV if c = 0 (overcloses by %.0e), %s"%(m,need,need/MPL,c0,(c0/need)**2,
          ', '.join('%.1e (c=%g)'%(v,c) for c,v in cs)))
print("\n3. SIGNALS: below the mu-e threshold the only decays are phi -> nu_i nu_j (i != j), lifetime >> 1e30 s: no visible line.")
print("   Linear couplings to nucleons and electrons are forbidden, so there is no fifth force either.")
