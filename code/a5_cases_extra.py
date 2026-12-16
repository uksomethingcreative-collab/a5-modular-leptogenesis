"""A5 cases I, IV, V, VI of Shang, Lu, Ding & King (arXiv:2601.09598), added in v1.2.
Alignments and best fits as read from the paper (Sec. 5.1.1, Tables 5-6). Each is validated by
reproducing the paper's predicted masses, angles and delta (see a5_extra_check.py)."""
import numpy as np
from a5_cases import Ul, mnu
pi=np.pi; e=lambda x: np.exp(1j*pi*x)
cases_extra={
 'I':  dict(Ya=[1,(-3+11j)/(13*np.sqrt(2)),(-3+11j)/(13*np.sqrt(2))], Ys=[1,0.239,-2.090], L='3', P='321', eta=1.223, r=0.090, ma=26.749,
            pred=dict(s12=0.295,s13=0.02221,s23=0.486,d=1.381,m2=8.577,m3=50.323,mbb=3.591), chi2=1.889),
 'IV': dict(Ya=[1,-0.558,-0.316], Ys=[1,0.585*e(4/5),0.855*e(1/5)], L="3'", P='321', eta=1.348, r=0.169, ma=38.658,
            pred=dict(s12=0.303,s13=0.02231,s23=0.456,d=1.438,m2=8.578,m3=50.323,mbb=3.642), chi2=3.553),
 'V':  dict(Ya=[1,0.148*e(4/5),2.140*e(-4/5)], Ys=[1,0.585*e(2/5),0.855*e(3/5)], L='3', P='231', eta=1.177, r=0.749, ma=8.457,
            pred=dict(s12=0.295,s13=0.02238,s23=0.512,d=1.616,m2=8.603,m3=50.302,mbb=3.606), chi2=9.320),
 'VI': dict(Ya=[1,0.558*e(1/5),0.316*e(-1/5)], Ys=[1,0.585*e(2/5),0.855*e(3/5)], L="3'", P='231', eta=0.652, r=0.169, ma=38.658,
            pred=dict(s12=0.303,s13=0.02232,s23=0.544,d=1.562,m2=8.572,m3=50.326,mbb=3.641), chi2=13.837),
}
