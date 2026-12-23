from pilot import *
"""Five-fold over the thirty learning boxes less the odd one; the ten test boxes are not read."""
W=arrangements(PI+"/boxes.txt"); R={k:v for k,v in results("../pres").items() if k[:2]=="tr" and k!="train29"}; L=W["train00"][0]; ks=sorted(R); p=[ks[i] for i in np.random.default_rng(0).permutation(len(ks))]
pack=lambda c:(8,L,np.array([W[k][1] for k in c]),np.array([R[k][0] for k in c]),np.array([R[k][1] for k in c])); a=[];f=[]
for q in range(5):
    out=p[q::5]; s=LR.Surface("lr",int(os.environ.get("M","300"))).fit([pack([k for k in p if k not in out])],sE=float(os.environ.get('SE','0.1')),sF=float(os.environ.get('SF','1.0'))); e=jax.jit(jax.value_and_grad(s.energy(8,L)))
    for k in out: E,G=e(jnp.array(W[k][1])); a.append((float(E)-R[k][0])/8); f.append(-np.array(G)-R[k][1])
a=np.array(a); print(os.environ.get("N"),"energy %+.3f rms %.3f, force %.2f"%(a.mean(),np.sqrt((a**2).mean()),np.sqrt((np.array(f)**2).mean())),flush=True)
