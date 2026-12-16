import json, numpy as np
obs=6.1e-10; tags=['dme0','dmeT','be2f']
D={t:json.load(open('../data/a5_extra_scan_%s.json'%t)) for t in tags}
lM=np.array(D['dme0']['lM']); xs=D['dme0']['xs']
def lab(x): return ("1/%g"%(1/x)) if x<1 else "%g"%x
for k in D['dme0']['grid']:
    print("=== case",k," (min lighter-N mass with eta_B>=6.1e-10, right sign; M_lighter<=3e12 only)")
    for i,x in enumerate(xs):
        row=[]
        for t in tags:
            G=np.array(D[t]['grid'][k][i]); Ml=np.minimum(10**lM,x*10**lM)
            ok=(G>=obs)&(Ml<=3e12)
            row.append(Ml[ok].min() if ok.any() else None)
        rob = all(r is not None for r in row)
        print("  x=%-6s dme0 %-8s dmeT %-8s be2f %-8s %s"%(lab(x),*[("%.1e"%r if r else "-") for r in row],"ROBUST (all three) from %.1e"%max(row) if rob else ""))
