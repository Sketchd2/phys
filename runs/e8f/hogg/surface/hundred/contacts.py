import numpy as np,warnings; warnings.filterwarnings("ignore")
from mace.calculators import MACECalculator; from ase.io import read
c=MACECalculator(model_paths="w_B39/B39_stagetwo.model",device="cpu",default_dtype="float32")
c2=MACECalculator(model_paths="w_F39/F39_stagetwo.model",device="cpu",default_dtype="float32")
X=[];Y=[]
for k in ["w03","w07","w11","w15","w19","w23"]:
    a=read(f"../sets/{k}.xyz"); f=a.arrays["REF_forces"].copy(); d=a.get_all_distances(mic=True); m=np.arange(24)//3
    a.calc=c; g=1000*(a.get_forces()-f); a.calc=c2; h=1000*(a.get_forces()-f)
    dd=np.where(m[:,None]==m[None],9,d); s=np.array([3.0,1.2][0:1]); near=np.array([min(dd[i,j]-(2.75 if i%3==0 and j%3==0 else 1.85 if (i%3==0)!=(j%3==0) else 2.3) for j in range(24) if m[j]!=m[i]) for i in range(24)])
    e=np.sqrt((g**2).mean(1)); e2=np.sqrt((h**2).mean(1)); X+=list(near); Y+=list(e)
    R=a.positions.reshape(8,3,3)
    if k=="w19":
        o=np.argsort(-e)[:7]
        for i in o: 
            j=np.argmin(dd[i]); print(k,"OHH"[i%3],i,"err %.0f (cheap-first %.0f) of %.0f; nearest other %s at %.2f; own bond %.2f"%(e[i],e2[i],1000*np.sqrt((f[i]**2).mean()),"OHH"[j%3],dd[i,j],d[i].reshape(-1)[m==m[i]][1:].min() if i%3==0 else d[i,i//3*3]))
        print("corr of the two networks' errors",np.corrcoef(g.ravel(),h.ravel())[0,1])
X,Y=np.array(X),np.array(Y)
for lo,hi in ((-9,-.35),(-.35,-.2),(-.2,-.05),(-.05,.2),(.2,9)):
    q=(X>=lo)&(X<hi); print("closest contact %.2f to %.2f A past usual: %d atoms, rms err %.0f"%(lo,hi,q.sum(),np.sqrt((Y[q]**2).mean())))
