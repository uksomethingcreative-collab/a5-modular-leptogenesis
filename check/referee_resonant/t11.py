import json,numpy as np,sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
D=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','data','a5_resonant.json')))
rs=[]
for k,v in D['res'].items():
    for o,G in v.items():
        sp=np.array(G['2RESsp']); mx=np.array(G['2RESmix']); r=sp/mx
        rs.append((k,o,r.min(),r.max(),np.sign(sp).min(),np.sign(sp).max()))
for x in rs: print("%-4s %s sp/mix %.2f-%.2f sign range %d..%d"%x)
import ulysses
from mysolver import *
h,Ms=build_h('II',1e6,1e-8,'sol'); H=np.zeros((3,3),complex); H[:,:2]=h
p={'m':-30,'M1':np.log10(Ms[0]),'M2':np.log10(Ms[1]),'M3':18.5}
for i in range(3):
    for j in range(3): p['Y%d%d_mag'%(i+1,j+1)]=abs(H[i,j]); p['Y%d%d_phs'%(i+1,j+1)]=np.angle(H[i,j])
u=ulysses.selectModel('2RES',which_param='manual'); u.setParams(p)
print("2RES %.3e  mine(osc,no spect) %.3e"%(u.EtaB,solve(h,Ms,osc=True)))
