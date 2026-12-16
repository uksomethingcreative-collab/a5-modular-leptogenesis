import numpy as np, warnings, ulysses
warnings.filterwarnings('ignore')
from model import takagi, std_params, pi
v=174.0
def run(h2, M1, M2, model='2DME', init=0):
    """h2: 3x2 ULYSSES-convention Yukawa, column0 <-> M1, column1 <-> M2"""
    cls={'2DME':ulysses.EtaB_2DME,'2BE2F':ulysses.EtaB_2BE2F}[model]
    E=cls(which_param='manual', initial_abundance=init)
    pd={'m':-3.,'M1':np.log10(M1),'M2':np.log10(M2),'M3':18.}
    H=np.zeros((3,3),complex); H[:,:2]=h2
    for i in range(3):
        for j in range(3):
            pd[f'Y{i+1}{j+1}_mag']=abs(H[i,j]); pd[f'Y{i+1}{j+1}_phs']=np.angle(H[i,j])
    E.setParams(pd)
    return float(np.real(E.EtaB)), E
def uly_delta(h2, Ms):
    m=-v**2*h2@np.diag(1/np.array(Ms))@h2.T     # ULYSSES m_tree
    # ULYSSES assumes m = U d U^T  ->  U^T m^* U ... takagi(m.conj()) gives W with W^T m^* W = d -> m = W^* d W^dag; so U = W^*
    W,d=takagi(m.conj()); U=W   # W^T m^* W = d  <=>  m = W d W^T
    s12,s13,s23,dl,J=std_params(U)
    return dict(s12=s12,s13=s13,s23=s23,delta_deg=np.degrees(dl),m2=d[1]*1e12,m3=d[2]*1e12)
