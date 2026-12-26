"""A drawing's snapshots asked again of newer networks: again.py NET,NET.. DRAWN OUTDIR [SKIP.conditions..]
Writes each file of `draw.py` over with the newer networks' disagreement (`f`, `u`, as there) for `choose.py`; conditions already solved are left out."""
import sys,glob,os,numpy as np
import torch; torch.set_num_threads(1)
from mace.calculators import MACECalculator; from ase import Atoms
nets,d,out,skip=sys.argv[1].split(","),sys.argv[2],sys.argv[3],{l.split("from ")[1].split()[0] for f in sys.argv[4:] for l in open(f)}
os.makedirs(out,exist_ok=True); C=[MACECalculator(model_paths=n,device="cpu",default_dtype="float32") for n in nets]
for f in sorted(glob.glob(d+"/c*.npz")):
    b=os.path.basename(f)
    if b[:-4] in skip: continue
    a=dict(np.load(f))
    for i in range(len(a["L"])):
        at=Atoms(["O","H","H"]*8,positions=a["R"][i],cell=[float(a["L"][i])]*3,pbc=True); E,F=[],[]
        for c in C: c.calculate(at,["energy","forces"]); E.append(c.results["energy"]); F.append(c.results["forces"])
        E,F=np.array(E),np.array(F); a["f"][i]=1e3*np.sqrt(((F-F.mean(0))**2).mean()); a["u"][i]=1e3*E.std(ddof=1)/24
    np.savez(out+"/"+b,**a)
