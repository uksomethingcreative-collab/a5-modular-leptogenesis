import numpy as np, itertools
from model import *
g=(1+s5)/2; w=np.exp(2j*pi/5); r2=np.sqrt(2)
S3=np.array([[1,-r2,-r2],[-r2,-g,1/g],[-r2,1/g,-g]])/s5
T3=np.diag([1,w,w**4])
T3p=np.diag([1,w**2,w**3])
def find3p():
    sols=[]
    vals=[g,-g,1/g,-1/g]
    for d0 in [1,-1]:
     for s in itertools.product([1,-1],repeat=2):
      for a,b,c in itertools.product(vals,repeat=3):
        S=np.array([[d0,s[0]*r2,s[1]*r2],[s[0]*r2,a,b],[s[1]*r2,b,c]])/s5
        if np.allclose(S@S,np.eye(3)) and np.allclose(np.linalg.matrix_power(S@T3p,3),np.eye(3)):
            y=np.array([1,-0.558,-0.316])
            if np.allclose(S@y,-y,atol=3e-3): sols.append(S)
    return sols
S3p=find3p()[0]
