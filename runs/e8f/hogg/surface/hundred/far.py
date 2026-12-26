import numpy as np
from ase.io import read
rng=np.random.default_rng(3); base=[0,1,2,4,5,6]; s=""
for n in range(3):
    M=[]
    for k in base: 
        R=read(f"../sets/w{k:02d}.xyz").positions.reshape(8,3,3); M+=[R[m]-R[m,0] for m in rng.permutation(8)[:2]]
    M=[M[i] for i in rng.permutation(12)[:8]]; L=30.0; P=[M[4*a+2*b+c]+15*np.array([a,b,c])+5 for a in(0,1) for b in(0,1) for c in(0,1)]
    s+=f'24\nLattice="{L} 0 0 0 {L} 0 0 0 {L}" Properties=species:S:1:pos:R:3:REF_forces:R:3 REF_energy=0.0 pbc="T T T" name=far{n}\n'
    for p in P:
        for i,x in enumerate(p): s+="OHH"[i]+" "+" ".join("%.9f"%v for v in x)+" 0.0 0.0 0.0\n"
for q in ("Q1","Q2"):
    n="A"+q; open(f"tr_{n}.xyz","w").write(open(f"tr_{q}.xyz").read()+s); [open(f"{a}_{n}.xyz","w").write(open(f"{a}_{q}.xyz").read()) for a in("va","te")]
