"""Page-Wootters toy model: a universe that does not change as a whole, yet has time inside it.
Universe = clock (N levels) + system (one spin). Global state |Psi> = (1/sqrt N) sum_t |t>_C (x) U_S^t |psi0>.
Checks:
 1. The whole is frozen: one step of the total evolution (clock tick (x) system step, inverse) leaves |Psi> unchanged.
 2. Inside it, read against the clock, the spin precesses: time.
 3. Looked at alone (clock traced out), the spin is a fixed mixed state: no change seen from outside.
 4. Clock and spin are entangled. Control: an unentangled frozen universe has no time inside it at all."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
N=24
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]).astype(complex)
w=2*np.pi/N                                    # one full turn of the spin per clock cycle
US=np.cos(w/2)*np.eye(2)-1j*np.sin(w/2)*sx     # exp(-i w sx/2)
psi0=np.array([1,0],complex)
S=np.zeros((N,2),complex); v=psi0.copy()
for t in range(N): S[t]=v; v=US@v
assert np.allclose(v,psi0*np.exp(-1j*np.pi)) or np.allclose(v,-psi0) or np.allclose(v,psi0)
# fix the sign so the cycle closes exactly (spin-1/2 picks up -1 after 2pi): use phase-corrected step
US=US*np.exp(1j*np.pi/N); S=np.zeros((N,2),complex); v=psi0.copy()
for t in range(N): S[t]=v; v=US@v
assert np.allclose(v,psi0)
Psi=S.flatten()/np.sqrt(N)                     # index = (clock t, spin s)
Shift=np.roll(np.eye(N),1,axis=0)              # |t> -> |t+1>
Utot=np.kron(Shift,US)
frozen=np.linalg.norm(Utot@Psi-Psi)
cond=[S[t]/np.linalg.norm(S[t]) for t in range(N)]
z=[np.real(c.conj()@sz@c) for c in cond]; y=[np.real(c.conj()@sy@c) for c in cond]
M=Psi.reshape(N,2); rhoS=M.T@M.conj()
sv=np.linalg.svd(M,compute_uv=False); p=sv**2; p=p[p>1e-12]; Sent=-(p*np.log2(p)).sum()
# control: frozen but unentangled universe: clock in uniform superposition, spin in an eigenstate of US
evals,evecs=np.linalg.eig(US); e0=evecs[:,np.argmin(abs(evals-1))]
Psi0=np.kron(np.ones(N)/np.sqrt(N),e0); M0=Psi0.reshape(N,2)
frozen0=np.linalg.norm(Utot@Psi0-Psi0)
z0=[np.real((M0[t]/np.linalg.norm(M0[t])).conj()@sz@(M0[t]/np.linalg.norm(M0[t]))) for t in range(N)]
sv0=np.linalg.svd(M0,compute_uv=False); p0=sv0**2; p0=p0[p0>1e-12]; S0=-(p0*np.log2(p0)).sum()
print("1. whole frozen: |U_total Psi - Psi| = %.1e"%frozen)
print("2. inside, read against the clock: <sz> goes %s"%", ".join("%.2f"%x for x in z[::4]))
print("3. spin alone (clock ignored): <sz> = %.3f, <sx> = %.3f, purity Tr rho^2 = %.3f (mixed, static)"%(np.real(np.trace(rhoS@sz)),np.real(np.trace(rhoS@sx)),np.real(np.trace(rhoS@rhoS))))
print("4. clock-spin entanglement = %.3f bits;  control (unentangled, also frozen %.1e): entanglement %.3f bits, <sz> inside = %s"%(Sent,frozen0,S0,", ".join("%.2f"%x for x in z0[::6])))
fig,ax=plt.subplots(1,2,figsize=(10,3.6),dpi=150)
t=np.arange(N)
ax[0].plot(t,z,'o-',label="spin read against the clock (entangled)",color="#2b6cb0")
ax[0].plot(t,z0,'s--',label="same, unentangled universe",color="#c05621")
ax[0].axhline(np.real(np.trace(rhoS@sz)),color="grey",lw=1,ls=":",label="spin seen from outside")
ax[0].set_xlabel("clock reading"); ax[0].set_ylabel("spin direction  ⟨σz⟩"); ax[0].set_ylim(-1.15,1.75); ax[0].legend(fontsize=7,loc="upper center",ncol=1)
ax[0].set_title("Time inside a frozen universe",fontsize=10)
ax[1].bar(["whole universe\nchange per tick","clock–spin\nentanglement (bits)","unentangled:\nentanglement"],[frozen,Sent,S0],color=["#718096","#2b6cb0","#c05621"])
ax[1].set_title("The whole is still; the parts are linked",fontsize=10)
plt.tight_layout(); plt.savefig("demos/page_wootters.png")
