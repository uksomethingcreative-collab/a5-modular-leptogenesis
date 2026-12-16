from reps import *
mp=np.linalg.matrix_power
def word(s,S,T):
    M=np.eye(3,dtype=complex)
    for ch in s:
        if ch=='S': M=M@S
        else: M=M@mp(T,int(ch))
    return M
Y2i=np.array([1,2.140,0.148]); Y2i[1]=(1+s5)/r2-0.148  # enforce S-eigen constraint
Y4i=np.array([1,-0.437,-0.437])
Y2pi=np.array([1,-0.558,-0.316])
# Y3'(4) at tau_ST: eigenvector of rho(ST) with eigenvalue e^{2 i pi/3}
w_,v_=np.linalg.eig(S3p@T3p); k=np.argmin(abs(w_-np.exp(2j*pi/3))); Y4pST=v_[:,k]/v_[0,k]
def norm1(v): return v/v[0]
def show(v): return ' '.join(f"{abs(x):.3f}e^{np.angle(x)/pi:+.3f}πi" for x in v)
print("Y3'(4)(tau_ST)",show(Y4pST), ' eigvals',np.round(np.angle(w_)/pi,3))
chk={
 'II Ya':(word('S3S2',S3,T3)@Y2i, cases['II']['Ya']),
 'II Ys':(word('S1',S3,T3)@Y4i, cases['II']['Ys']),
 'III Ya':(word('1S3S1',S3,T3)@Y2i, cases['III']['Ya']),
 'VII Ya':(word('4S1',S3,T3)@Y2i, cases['VII']['Ya']),
 'VIII Ys':(word('3S2S4',S3p,T3p)@Y4pST, cases['VIII']['Ys']),
}
for k,(a,b) in chk.items(): print(k,'group:',show(norm1(a)),'| paper:',show(b))
