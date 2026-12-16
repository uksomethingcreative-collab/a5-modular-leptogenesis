import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from a5h import *
import itertools, json
from multiprocessing import Pool
Rs=[0.1,0.2,0.3,0.5,0.7,1.5,2,3,5,10,20]; Ms=[1e10,3e10,1e11,3e11,1e12]
setups=[('2DME',0),('2DME',1),('2BE2F',0)]
def job(a):
    k,Ml,R,(mod,init)=a; cs=cases[k]
    Matm,Msol=(Ml,R*Ml) if R>=1 else (Ml/R,Ml)
    h,M1,M2=ordered(uly_h(cs,Matm,Msol),Matm,Msol)
    try: return (k,Ml,R,mod,init,run(h,M1,M2,mod,init)[0])
    except Exception as e: return (k,Ml,R,mod,init,float('nan'))
if __name__=='__main__':
    jobs=list(itertools.product(list(cases),Ms,Rs,setups))
    with Pool(8) as p: out=p.map(job,jobs,chunksize=4)
    json.dump(out,open('scan.json','w'))
