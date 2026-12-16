import json, numpy as np
out=json.load(open('scan.json'))
D={}
for k,Ml,R,mod,init,e in out: D[(k,mod,init,R,Ml)]=e
Rs=[0.1,0.2,0.3,0.5,0.7,1.5,2,3,5,10,20]; Ms=[1e10,3e10,1e11,3e11,1e12]
obs=6.1e-10
for k in ['II','III','VII','VIII','IX']:
  print(f"=== Case {k}  (EtaB/1e-10; rows Msol/Matm, cols M_lightest = {[f'{m:.0e}' for m in Ms]})")
  for mod,init in [('2DME',0),('2DME',1),('2BE2F',0)]:
    print(f"  -- {mod} init={'thermal' if init else 'zero'}")
    for R in Rs:
        row=[D[(k,mod,init,R,M)] for M in Ms]
        # min M with eta>=obs via log interpolation between grid points
        mmin=None
        for i in range(len(Ms)):
            if row[i]>=obs:
                if i==0: mmin=f"<={Ms[0]:.0e}"
                elif row[i-1]>0: 
                    x=np.interp(np.log(obs),[np.log(row[i-1]),np.log(row[i])],[np.log(Ms[i-1]),np.log(Ms[i])]); mmin=f"{np.exp(x):.1e}"
                else: mmin=f"~{Ms[i]:.0e}"
                break
        print(f"   R={R:<4}: "+' '.join(f"{x*1e10:+8.2f}" for x in row)+f"   minM1(eta>=6.1e-10)={mmin}")
