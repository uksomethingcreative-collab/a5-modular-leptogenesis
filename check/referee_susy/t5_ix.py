from common import *
for x in [0.6,0.65,0.7,0.75,0.8]:
    row=[]
    for M1 in [1e11,2e11,3e11,5e11,1e12]:
        h,Ma,Mb=build_h('IX',x,M1)
        p={'m':-30,'M1':np.log10(Ma),'M2':np.log10(Mb),'M3':18.5}
        for i in range(3):
            for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(h[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(h[i,j])
        out=[]
        for ia in [0,1]:
            u=ulysses.selectModel('2DME',which_param='manual',initial_abundance=ia); u.setParams(p); out.append(u.EtaB.real)
        row.append("%.0e:%+.1e/%+.1e"%(M1,*out))
    print("IX x=%.2f "%x," ".join(row))
