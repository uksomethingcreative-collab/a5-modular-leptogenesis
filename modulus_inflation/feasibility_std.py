"""Section 8.3 redone in the standard canonical normalisation (phi = x/sqrt2), at the two retuned points that give Planck n_s
(kw_retuned_point_output.txt / kw_mass_fixed_output.txt): m_phi(omega) = 1.20e12 and 1.99e12 GeV.
Reheating Gamma = c^2 m^3/(4 pi M_Pl^2); inflaton-fed threshold T_min(M1) from inflaton/nonthermal_output.txt, scaled as 1/M1."""
import numpy as np
MPL=2.435e18; g=106.75
Tmin3e11={'SM':2.41e8,'MSSM':1.22e8}
for m in (1.20e12,1.99e12):
    print("m_phi = %.2e GeV (kinematic limit M1 < %.1e GeV)"%(m,m/2))
    for c in (0.3,1,3):
        G=c**2*m**3/(4*np.pi*MPL**2); T=(90/(np.pi**2*g))**0.25*np.sqrt(G*MPL)
        line="  c=%-3g T_RH %.1e GeV |"%(c,T)
        for th,t0 in Tmin3e11.items():
            for M1 in (3e11,0.9*m/2):
                if M1<m/2: line+=" %s M1 %.1e: BR >= %.2f;"%(th,M1,t0*3e11/M1/T)
        print(line)
