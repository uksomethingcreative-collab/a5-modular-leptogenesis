"""Reheating knee in the inflationary gravitational-wave background. Modes that re-entered the horizon during the
inflaton-dominated (matter-like) reheating era are suppressed (roughly as f^-2); the knee sits at the frequency of the
mode entering at T_RH:  f_RH = (1/2pi) (g*s0/g*s)^(1/3) T0 * 1.66 sqrt(g*) T_RH / M_Pl.
Plateau below the knee (radiation era):  Omega_GW h^2 = (A_T/24) Omega_r h^2 (g*/g*0) (g*s0/g*s)^(4/3), A_T = r A_s,
with a small red tilt n_T = -r/8 from the CMB pivot (k* = 0.05/Mpc, f* = 7.7e-17 Hz)."""
import numpy as np
GEV2HZ=1.519e24; T0=2.35e-13; MPL=1.22e19; AS=2.1e-9; OR=4.18e-5
def fRH(T,g=106.75): return (1/(2*np.pi))*(3.91/g)**(1/3)*T0*1.66*np.sqrt(g)*T/MPL*GEV2HZ
def omega(r,f,g=106.75): return (r*AS/24)*OR*(g/3.36)*(3.91/g)**(4/3)*(f/7.7e-17)**(-r/8)
for name,T,g in [('cool fork, MSSM edge',3e6,228.75),('cool fork',1e7,228.75),('cool fork, upper',1e8,228.75),
                 ('hot fork, lowest (SM, case VIII)',1.4e10,106.75),('hot fork',1e13,106.75)]:
    print('%-34s T_RH %.0e GeV -> knee at %.2g Hz'%(name,T,fRH(T,g)))
print('plateau Omega_GW h^2 for r = 0.03 at 1 Hz: %.1e ; for r = 0.01: %.1e'%(omega(0.03,1.0),omega(0.01,1.0)))
