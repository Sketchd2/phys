import sys,os,glob,re,numpy as np
sys.path[:0]=["/home/user/phys/runs/e8f/hogg/surface/hundred"]
from lone import *
D="/home/user/phys/runs/e8f/hogg/surface/hundred/"; A_,Q=load("/tmp/claude-0/s/852951123482/scratchpad/res/runs/pc/results/008-lone-df2"); l=Lone(sorted(A_),A_,Q,9); c=jnp.array(l.c); f=jax.jit(jax.vmap(lambda x:basis(x,l.W)@c)); m=float(min(np.array(f(jnp.array([a[1] for a in A_.values()])))))
B_={**boxes(D+"first.txt"),**boxes(D+"rest.txt")}; C={L.split()[0]:L.split() for L in open(D+"conditions.txt")}; rows=[]
for k in sorted(B_):
    p=D+f"results/boxes/{k}.txt"
    if not os.path.exists(p): continue
    E,F=result(p); own=np.array(f(jnp.array(B_[k][1]).reshape(-1,3,3))); T=float(C[k][2]); rows.append((k,C[k][1],T,float(C[k][4]),(E-own.sum())/8,(own-m).mean(),own.max()-m,np.abs(F).max()))
print("between = what the molecules are to each other, own = bonds' strain, kcal/mol a water")
for kind in("ice","liquid","thin"):
    for r in sorted((r for r in rows if r[1]==kind),key=lambda r:r[2]): print("%s %-6s %4.0f K %.3f  between %+6.2f  own %5.1f (worst %5.1f)  largest force %4.0f"%r)

