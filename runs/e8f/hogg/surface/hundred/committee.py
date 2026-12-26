import sys,numpy as np,warnings; warnings.filterwarnings("ignore")
from mace.calculators import MACECalculator; from ase.io import read
te=["w03","w07","w11","w15","w19","w23"]; N=sys.argv[1:]; C=[MACECalculator(model_paths=f"w_{m}/{m}_stagetwo.model",device="cpu",default_dtype="float32") for m in N]
E=[];F=[]
for c in C:
    e=[];f=[]
    for k in te:
        a=read(f"../sets/{k}.xyz"); r=a.arrays["REF_forces"].copy(); x=a.info["REF_energy"]; a.calc=c; e.append((a.get_potential_energy()-x)/24*1000); f.append(1000*(a.get_forces()-r))
    E.append(e);F.append(np.concatenate(f))
E=np.array(E);F=np.array(F); r=lambda x:np.sqrt((x**2).mean())
for i,n in enumerate(N): print(n,"force %.0f energy scatter %.1f"%(r(F[i]),E[i].std(ddof=1)))
print("mean of all: force %.0f energy scatter %.1f"%(r(F.mean(0)),E.mean(0).std(ddof=1)))
s=np.sqrt(((F-F.mean(0))**2).mean((0,2))); e=np.sqrt((F.mean(0)**2).mean(1)); o=np.argsort(-s)
print("atoms the networks disagree on most (top tenth): error %.0f; the rest %.0f; correlation of disagreement and error %.2f"%(r(e[o[:14]]),r(e[o[14:]]),np.corrcoef(s,e)[0,1]))
S=s.reshape(6,24); print("by box: disagreement",[int(r(x)) for x in S],"error",[int(r(x)) for x in e.reshape(6,24)])
