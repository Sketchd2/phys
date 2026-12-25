import sys,numpy as np,warnings; warnings.filterwarnings("ignore")
import torch; torch.set_num_threads(3)
from mace.calculators import MACECalculator; from ase.io import read
for m in sys.argv[1].split(","):
    c=MACECalculator(model_paths=f"w_{m}/{m}_stagetwo.model",device="cpu",default_dtype="float32"); D=[];F=[]
    for k in sys.argv[2].split(","):
        a=read(f"../sets/{k}.xyz"); e=a.info["REF_energy"]; f=a.arrays["REF_forces"].copy(); a.calc=c; d=(a.get_potential_energy()-e)/24*1000; g=a.get_forces()-f; D.append(d);F.append(g)
        x=g.reshape(-1,3,3).sum(1); print(m,k,"energy %+.1f meV/atom, force %.0f of %.0f meV/A, whole molecules %.0f"%(d,1000*np.sqrt((g**2).mean()),1000*np.sqrt((f**2).mean()),1000*np.sqrt((x**2).mean())))
    print(m,"mean %+.1f scatter %.1f meV/atom; force %.0f"%(np.mean(D),np.std(D,ddof=1),1000*np.sqrt(np.mean(np.concatenate(F)**2))))
