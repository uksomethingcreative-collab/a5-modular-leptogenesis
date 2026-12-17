from pts import *; import mydme; from mydme import *
yt=MTAU/V; ym=MMU/V; H=1.66*np.sqrt(GSTAR)
print("my tau width coeff x M1/MP: %.4e (ULY 485e-10); mu %.4e (ULY 1.7e-10)"%(8e-3*yt**2/H, 8e-3*ym**2/H))
# rerun with ULYSSES's rounded width coefficients
ft=485e-10/(8e-3*yt**2/H); fm=1.7e-10/(8e-3*ym**2/H)
import json; R=json.load(open('results.json'))
for r in R:
    h,M1,M2=hM(r['K'],r['x'],r['M1'] if r['x']<1 else r['M1'])
    e=solve(h,[M1,M2],r['init'],gfac_tau=8e-3*ft,gfac_mu=8e-3*fm)
    # discriminating variants
    import copy
    print("%-5s x=%-6.3g init=%d  ULY/mine(ULY widths) %.5f"%(r['K'],r['x'],r['init'],r['uly']/e))
