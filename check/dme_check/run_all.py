from pts import *; from mydme import *
import ulysses, json
def uly(h,M1,M2,init):
    p={'m':-30,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.5}
    for i in range(3):
        for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
    u=ulysses.selectModel('2DME',which_param='manual',initial_abundance=init); u.setParams(p); return float(np.real(u.EtaB)),u
out=[]
for K,x,Ml,init in PTS:
    h,M1,M2=hM(K,x,Ml)
    e_u,u=uly(h,M1,M2,init); e_m=solve(h,[M1,M2],init)
    e_m2=solve(h,[M1,M2],init,rtol=1e-11,atol=1e-17,zmin=1e-4)
    print("%-5s x=%-6.3g M1=%.1e init=%d  ULY %+.4e  mine %+.4e  ratio %.5f  (mine tight/zmin1e-4 %+.4e)"%(K,x,M1,init,e_u,e_m,e_u/e_m,e_m2),flush=True)
    out.append(dict(K=K,x=x,M1=M1,init=init,uly=e_u,mine=e_m,mine_tight=e_m2))
json.dump(out,open('results.json','w'),indent=1)
