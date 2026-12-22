"""Gravitino -> LSP bound on thermal leptogenesis for the A5 cases.
(1) Each thermally produced gravitino decays to one LSP. Y_3/2 = n/s = c * 1e-12 * T_RH/1e10 GeV, with c = 2.3 (Bolz-Brandenburg-
    Buchmuller, QCD only), 3.2 (Ellis et al. 1512.05701, incl. electroweak: 4.48e-11 n/n_rad = 3.2e-12 n/s) and 4.5 (about
    a factor 2 above BBB, Rychkov-Strumia hep-ph/0701104). Omega h^2 = 2.744e8 GeV^-1 * m_LSP * Y <= 0.12 gives m_LSP,max(T_RH).
(2) Re-annihilation: if the gravitino decays at T_d while LSPs annihilate efficiently, their yield is capped at
    Y_ann = 3.79/(sqrt(g*) <sv> M_Pl T_d)   [from n<sv> = H at T_d].  <sv> is calibrated so that the thermal relic is the
    observed DM at 2.9 TeV (wino) and 1.1 TeV (higgsino): <sv> = 2.2e-26 cm^3/s * (m_th/m)^2 (s-wave scaling).
    Gamma_3/2 = (193/384 pi) m^3/Mbar^2 (all MSSM channels open), T_d from Gamma = H(T_d).
    The bound disappears when Y_ann * 2.744e8 * m <= 0.12, i.e. above a minimum gravitino mass, computed here."""
import json, numpy as np
from scipy.optimize import brentq
MPL=1.22e19; MBAR=2.435e18; CM3S=1/1.167e-17   # 1 GeV^-2 = 1.167e-17 cm^3/s
gT=[(1e-3,10.75),(0.1,10.75),(0.15,17.0),(0.3,61.75),(1.5,75.75),(5,86.25),(50,96.25),(200,106.75)]
def gstar(T): 
    x=[np.log(a) for a,b in gT]; return float(np.interp(np.log(T),x,[b for a,b in gT]))
def Hub(T): return 1.66*np.sqrt(gstar(T))*T**2/MPL
def Td(m32): G=193/(384*np.pi)*m32**3/MBAR**2; return np.exp(brentq(lambda l: np.log(Hub(np.exp(l))/G),np.log(1e-8),np.log(1e8)))
def sv(kind,m): return 2.2e-26*CM3S*({'wino':2900,'higgsino':1100}[kind]/m)**2
def m32_min(kind,m):
    Ymax=0.12/(2.744e8*m)
    f=lambda l: np.log(3.79/(np.sqrt(gstar(Td(np.exp(l))))*sv(kind,m)*MPL*Td(np.exp(l)))/Ymax)
    l=brentq(f,np.log(1e4),np.log(1e9)); T=Td(np.exp(l))
    return np.exp(l),T,T<m/20.   # last flag: decay happens after LSP freeze-out (re-annihilation regime)
TRH={}
for f in ('trh_0.json','trh_1.json'):
    for k,v in json.load(open(f)).items(): TRH[k]=v['best'][2]
TRH['VIII']=min(TRH['VIII'],1.10e10)  # refined grid (trh_refine.txt; 1.09e10 before the v1.9.1 sin^2(beta) erratum)
TRH['VII']=min(TRH['VII'],1.48e10); TRH['VI']=min(TRH['VI'],1.96e10)
print("Minimum reheating temperature (MSSM DME, tan b = 10) and largest LSP mass allowed by Omega_LSP h^2 <= 0.12")
print("case   T_RH,min      m_LSP,max for c = 2.3 / 3.2 / 4.5")
for k in ('VIII','V','VII','VI','II'):
    T=TRH[k]; ms=[0.12/(2.744e8*c*1e-12*T/1e10) for c in (2.3,3.2,4.5)]
    print("%-5s  %.2e GeV   %4.0f / %4.0f / %4.0f GeV"%(k,T,*ms))
print("\nGravitino mass above which LSP re-annihilation removes the bound (any T_RH):")
for kind,ms in (('higgsino',(100,150,210,300)),('wino',(660,1000,1500,2000))):
    for m in ms:
        g,T,flag=m32_min(kind,m); print("  %-8s m=%4d GeV: m3/2 > %.1e GeV (decay at T_d = %.2f GeV, %s)"%(kind,m,g,T,'re-annihilation' if flag else 'before freeze-out'))
