import numpy as np, itertools
pi=np.pi; e=lambda x: np.exp(1j*pi*x)
cases={
 'II':  dict(Ya=[1,0.148*e(-4/5),2.140*e(4/5)], Ys=[1,1.144*e(4/5),1.144*e(-4/5)], L='3', P='231', eta=1.313, r=0.609, ma=7.596,
            pred=dict(s12=0.305,s13=0.02233,s23=0.485,d=1.019,m2=8.589,m3=50.314,mbb=3.213)),
 'III': dict(Ya=[1,0.685*e(2/5),1.560*e(3/5)], Ys=[1,-0.437,-0.437], L='3', P='231', eta=1.331, r=1.047, ma=11.223,
            pred=dict(s12=0.305,s13=0.02233,s23=0.512,d=1.155,m2=8.576,m3=50.324,mbb=3.521)),
 'VII': dict(Ya=[1,1.560*e(-3/5),0.685*e(-2/5)], Ys=[1,-0.437,-0.437], L='3', P='312', eta=0.670, r=1.050, ma=11.219,
            pred=dict(s12=0.305,s13=0.02231,s23=0.487,d=1.844,m2=8.596,m3=50.309,mbb=3.521)),
 'VIII':dict(Ya=[1,-0.558,-0.316], Ys=[1,0.855*e(-3/5),0.585*e(-2/5)], L="3'", P='321', eta=0.328, r=0.230, ma=37.369,
            pred=dict(s12=0.305,s13=0.02244,s23=0.575,d=1.197,m2=8.571,m3=50.327,mbb=3.602)),
 'IX':  dict(Ya=[1,0.685*e(2/5),1.560*e(3/5)], Ys=[1,-0.437,-0.437], L='3', P='321', eta=1.686, r=1.113, ma=10.899,
            pred=dict(s12=0.305,s13=0.02222,s23=0.514,d=1.981,m2=8.597,m3=50.308,mbb=3.215)),
}
Ul={'3':np.array([[0.795*e(4/5),0.429*e(4/5),0.429*e(-1/5)],[0.429*e(-2/5),0.897*e(3/5),0.103*e(3/5)],[0.429,0.103,0.897]]),
    "3'":np.array([[0.695*e(-2/5),0.695*e(3/5),0.188*e(-2/5)],[0.594*e(1/5),0.406*e(1/5),0.695*e(-4/5)],[0.406,0.594,0.695]])}
def mnu(c,norm):
    Ya=np.array(c['Ya'],complex); Ys=np.array(c['Ys'],complex)
    if norm: Ya=Ya/np.linalg.norm(Ya); Ys=Ys/np.linalg.norm(Ys)
    ms=c['r']*c['ma']
    return c['ma']*np.outer(Ya,Ya)+ms*np.exp(1j*pi*c['eta'])*np.outer(Ys,Ys), Ya, Ys
if __name__=="__main__":
    for k,c in cases.items():
        for norm in [False,True]:
            m,_,_=mnu(c,norm); w=np.sqrt(np.abs(np.linalg.eigvalsh(m@m.conj().T)))
            print(k,"norm" if norm else "raw ", np.round(w,3), "paper m2,m3:",c['pred']['m2'],c['pred']['m3'])
        print("  unitarity check U_l:",np.round(np.abs(Ul[c['L']].conj().T@Ul[c['L']]),3).diagonal(), np.round(abs(Ul[c['L']].conj().T@Ul[c['L']])[0,1],3))
