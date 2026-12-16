from model import *
def observables(M, Ul):
    Uv,d=takagi(M)
    U=Ul.conj().T@Uv
    s12,s13,s23,dl,J=std_params(U)
    beta=(2*np.angle(U[0,1]*np.conj(U[0,2]))-2*dl)%(2*pi)
    Mp=Ul.T@M@Ul
    return dict(s12=s12,s13=s13,s23=s23,d=dl/pi,beta=beta/pi,m2=d[1],m3=d[2],mbb=abs(Mp[0,0]),col1=abs(U[:,0]))
if __name__=='__main__':
    for k,cs in cases.items():
        o=observables(Mnu_flav(cs),Ulfull(cs))
        print(k,' '.join(f"{a}={np.round(b,4)}" for a,b in o.items()))
        print('   paper:',cs['tab'])
