import sys, os, numpy as np, warnings; warnings.filterwarnings("ignore")
R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))
sys.path.insert(0,R+'/susy'); sys.path.insert(0,R+'/code')
import ulysses
from a5_cases import cases
from a5_lepto import basis, h_matrix
import susy_uls
def build_h(k,x,M1):
    c=cases[k]; sc,perm,conj,B,_=basis(c)
    Matm,Msol=(M1,M1*x) if x>=1 else (M1/x,M1)
    ca,cs=h_matrix(c,B,conj,Matm,Msol)
    cols=(ca,cs) if Matm<=Msol else (cs,ca); Ma,Mb=min(Matm,Msol),max(Matm,Msol)
    h=np.zeros((3,3),complex); h[:,0]=cols[0]; h[:,1]=cols[1]
    return h,Ma,Mb
