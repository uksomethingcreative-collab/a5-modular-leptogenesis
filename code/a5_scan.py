import numpy as np, warnings, time, json, sys
warnings.filterwarnings("ignore")
from a5_lepto import cases, basis, etaB
obs=6.1e-10
lM=np.arange(9.5,13.76,0.25)
xs=[1/1000,1/100,1/30,1/10,1/5,1/3,1/2,1/1.5,1.5,2,3,5,10,30,100,1000]   # x = M_sol/M_atm
model=sys.argv[1]; only=sys.argv[2:] or list(cases)
out={}
t0=time.time()
for k in only:
    c=cases[k]; sc,perm,conj,B,_=basis(c); grid=[]
    for x in xs:
        row=[]
        for l in lM:
            Ma=10**l; Ms=x*Ma
            try: e,_=etaB(model,c,B,conj,Ma,Ms)
            except Exception as ex: e=float('nan')
            row.append(float(e))
        grid.append(row)
    out[k]=grid
    G=np.array(grid)
    # min lighter mass with eta_B >= obs (right sign)
    ok=G>=obs; Mlight=np.array([[min(10**l, x*10**l) for l in lM] for x in xs])
    print("%-4s [%s] max eta_B %+.2e  min-max %+.2e  | right-sign viable points: %d/%d | min M_lighter viable: %s  (%.0fs)"%(
        k,model,np.nanmax(G),np.nanmin(G),ok.sum(),ok.size,("%.1e"%Mlight[ok].min()) if ok.any() else "none",time.time()-t0),flush=True)
json.dump({'lM':list(lM),'xs':xs,'grid':out},open('../data/a5_scan_%s.json'%model,'w'))
