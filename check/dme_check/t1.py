from pts import *; from mydme import *
h,M1,M2=hM('II',1/3,2e11); M=[M1,M2]
for i in range(2):
    E=eps_matrix(h,M,i); print(i, np.allclose(E,E.conj().T), np.real(np.diag(E)), eps_diag_check(h,M,i))
import time
for p in PTS[:3]:
    t=time.time(); h,M1,M2=hM(*p[:3]); print(p, solve(h,[M1,M2],p[3]), time.time()-t)
