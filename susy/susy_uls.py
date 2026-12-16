"""Approximate MSSM version of ULYSSES Boltzmann leptogenesis (Antusch-King-Riotto conventions):
 - CP asymmetry: MSSM loop function f_MSSM(y)=sqrt(y)[2/(1-y)-ln((1+y)/y)] replaces SM f; the
   lepton-number-conserving self-energy term doubles (2/3 -> 4/3 in ULYSSES's normalisation)
 - Yukawa h = m_D / v_u with v_u = 174 sin(beta)
 - m*_MSSM = sin^2(beta) * 1.46e-3 eV: ULYSSES's SM default m* = 1.0e-3 eV times sqrt(228.75/106.75) = 1.464
   (coded as 1.58/1.08, the textbook MSSM/SM ratio), before the sneutrino halving below
 - g* = 228.75; final conversion: a_sph 8/23 (vs 28/79), dilution 106.75/228.75
 - sneutrinos: N and N~ decay and inverse-decay identically, so the source AND the washout double:
   washout via K -> 2K (m* halved), source via an extra x2 in the final normalisation (in strong washout,
   the source term eps*D*(N-Neq) is independent of D). Valid when total K1 >> 1 (here K1 ~ 16-62). The size of the washout enhancement is the main
   systematic: plausible alternatives (4/3 to 4) move eta by x0.45-1.6.
 Check: CSD(3) hierarchical benchmark gives eta_MSSM/eta_SM = 1.26 (analytic estimate 1.21-1.29).
 Also applies the ULYSSES 3.0.2 2BE2F eps_ee bug fix (code/uls_fix.py) to SM and MSSM runs alike.
 Only 2BE2F/2BE3F are patched; other solvers would silently use SM asymmetries, so run() refuses them in SUSY mode.
Flavour regime: 2F for (1+tan^2b)1e9 < M1 < (1+tan^2b)1e12, 3F below.
"""
import numpy as np, types, warnings, ulysses, sys, os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','code'))
import uls_fix  # noqa: F401  (applies the 2BE2F eps_ee fix)
warnings.filterwarnings("ignore")
def fC(y):  return np.sqrt(y)*(1+1/(1-y)-(1+y)*np.log((1+y)/y))     # SM (Covi et al.)
def fS(y):  return np.sqrt(y)*(2/(1-y)-np.log((1+y)/y))             # MSSM
def f1_mssm(self,r): return -(2/3)*r*fS(r*r)                          # ULYSSES normalisation (checked: f1_SM = -(2/3) r fC(r^2))
def _eps_ab(self,i,j,a,b,cse):
    l=self.h; lc=np.conjugate(l); M=self.DM; ls=np.conjugate(l.T)@l
    pref=(3/(32*np.pi))/ls[i,i]; out=0
    for k in range(3):
        if k==i: continue
        first=1j*(ls[k,i]*l[a,i]*lc[b,k]-ls[i,k]*l[a,k]*lc[b,i])*(M[i,i]/M[k,k])*self.f1(M[k,k]/M[i,i])
        second=1j*cse*(1/((M[k,k]/M[i,i])**2-1.))*(l[a,i]*lc[b,k]*ls[i,k]-lc[b,i]*l[a,k]*ls[k,i])
        out+=first+second
    return pref*out
def patch(u,susy):
    if not susy: return u
    u.f1=types.MethodType(f1_mssm,u)
    u.epsilon1ab=types.MethodType(lambda self,a,b:_eps_ab(self,0,None,a,b,4./3.),u)
    u.epsilon2ab=types.MethodType(lambda self,a,b:_eps_ab(self,1,None,a,b,4./3.),u)
    return u
def run(h,M1,M2,susy=False,tanb=10.,model=None):
    sb=np.sin(np.arctan(tanb)) if susy else 1.0
    if model is None:
        if susy: model='2BE2F' if M1>(1+tanb**2)*1e9 else '2BE3F'
        else:    model='2BE2F' if M1>1e9 else '2BE3F'
    if susy:
        if model not in ('2BE2F','2BE3F'): raise ValueError('SUSY patch only covers 2BE2F/2BE3F')
        if M1>(1+tanb**2)*1e12: warnings.warn('M1 above (1+tan^2b)1e12: one-flavour regime, not modelled')
    kw=dict(which_param='manual')
    if susy: kw.update(vev=174.0*sb, mstar=0.5*1e-12*(1.58/1.08)*sb**2, gstar=228.75,
                       normfact=0.013*((8/23)/(28/79))*(106.75/228.75)*2)
    u=patch(ulysses.selectModel(model,**kw),susy)
    hh=h/sb
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3):
            p['Y%d%d_mag'%(i+1,j+1)]=abs(hh[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(hh[i,j])
    u.setParams(p); return u.EtaB, model
