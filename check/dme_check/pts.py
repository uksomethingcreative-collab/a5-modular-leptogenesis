import sys, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','code'))
from a5_cases import cases; from a5_cases_extra import cases_extra
from a5_lepto import basis, h_matrix
allc=dict(cases); allc.update(cases_extra)
def hM(K,x,Ml):
    c=allc[K]; sc,perm,conj,B,_=basis(c)
    Ma,Ms=(Ml,x*Ml) if x>=1 else (Ml/x,Ml)
    ca,cs=h_matrix(c,B,conj,Ma,Ms)
    cols,M1,M2=((ca,cs),Ma,Ms) if Ma<=Ms else ((cs,ca),Ms,Ma)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    return h,M1,M2
PTS=[('II',1/10,2e11,0),('II',1/5,2e11,0),('II',1/3,2e11,0),('II',1/2,2e11,0),
     ('II',1/10,2e11,1),('II',1/5,2e11,1),('II',1/3,2e11,1),('II',1/2,2e11,1),
     ('VII',1/10,1e11,0),('VII',1/10,1e11,1),('VIII',1/10,1e11,0),('III',10,1e12,0),('I',10,1e12,0),('IX',0.75,3e11,1)]
