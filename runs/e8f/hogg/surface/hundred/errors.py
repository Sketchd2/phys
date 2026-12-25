import sys,numpy as np,warnings; warnings.filterwarnings("ignore")
import torch; torch.set_num_threads(4)
from mace.calculators import MACECalculator; from ase.io import read
te=["w03","w07","w11","w15","w19","w23"]; P={}
for m in sys.argv[1:]:
    c=MACECalculator(model_paths=f"w_{m}/{m}_stagetwo.model",device="cpu",default_dtype="float32"); D=[];G=[]
    for k in te:
        a=read(f"../sets/{k}.xyz"); e=a.info["REF_energy"]; f=a.arrays["REF_forces"].copy(); a.calc=c; D.append((a.get_potential_energy()-e)/24*1000); G.append(1000*(a.get_forces()-f))
    P[m]=(np.array(D),np.concatenate(G)); print(m,"energy",np.round(D,1),"scatter %.1f; force %.0f"%(np.std(D,ddof=1),np.sqrt((P[m][1]**2).mean())),"by box",[int(np.sqrt((g**2).mean())) for g in G])
if "B18c" in P and "B18" in P:
    d=(P["B18"][0]+P["B18c"][0])/2; g=(P["B18"][1]+P["B18c"][1])/2; print("mean of B18 and B18c: scatter %.1f force %.0f"%(np.std(d,ddof=1),np.sqrt((g**2).mean())))
