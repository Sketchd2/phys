import sys; from pilot import *
"""Same boxes, same folds. LABEL=dft or standin (its own lone molecule and charges); per-temperature errors."""
lab=sys.argv[1]; W=arrangements(PI+"/boxes.txt"); R=results("../pres"); tr=sorted(k for k in R if k[:2]=="tr"); Tk={k:(300,400,600)[int(k[5:])//10] for k in tr}
tr=[tr[i] for i in np.random.default_rng(3).permutation(len(tr))][:28]
lonef=lone
if lab=="standin":
    q=truth.Q0; truth.Q0=0.35; t=truth.make(8,W[tr[0]][0]); v=jax.jit(jax.value_and_grad(t)); 
    for k in tr: E,G=v(jnp.array(W[k][1])); R[k]=(float(E),-np.array(G))
    LR.make=truth.make; lonef=truth.make(8,W[tr[0]][0],alone=True)
pack=lambda ks:(8,W[ks[0]][0],np.array([W[k][1] for k in ks]),np.array([R[k][0] for k in ks]),np.array([R[k][1] for k in ks]))
g=jax.jit(jax.grad(lonef)); a={300:[],400:[],600:[]}; f={300:[],400:[],600:[]}; f0=[]; B=[]
only=[k for k in tr if len(sys.argv)<3 or Tk[k]<=int(sys.argv[2])]
for q in range(4):
    te=only[q::4]; s=LR.Surface('lr',int(os.environ.get('M','300'))).fit([pack([k for k in only if k not in te])],sE=float(os.environ.get('SE','0.05')),sF=float(os.environ.get('SF','0.3'))); e=jax.jit(jax.value_and_grad(s.energy(8,W[te[0]][0])))
    for k in te: X=jnp.array(W[k][1]); E,G=e(X); a[Tk[k]].append((float(E)-R[k][0])/8); f[Tk[k]].append(-np.array(G)-R[k][1]); B.append((k,(float(E)-R[k][0])/8,np.abs(f[Tk[k]][-1]).max())); f0.append(R[k][1]+np.array(g(X)))
print(sys.argv[1:],"size %.1f |"%np.sqrt((np.array(f0)**2).mean())," | ".join("%d K: energy %+.3f +- %.3f, force %.2f"%(T,np.mean(a[T]),np.std(a[T]),np.sqrt((np.array(f[T])**2).mean())) for T in a if a[T]),flush=True)

if os.environ.get("EACH"):
    for k,x,y in sorted(B,key=lambda b:-abs(b[1]))[:6]:
        X=W[k][1]; L=W[k][0]; O=X[::3]; d=O[:,None]-O[None]; d-=L*np.round(d/L); r=np.sqrt((d**2).sum(-1))+9*np.eye(8); Hh=X[np.arange(24)%3>0]; e=O[:,None]-Hh[None]; e-=L*np.round(e/L); q=np.sqrt((e**2).sum(-1)); q[np.arange(16)//2,np.arange(16)]=9
        print(k,Tk[k],"energy off %+.3f, worst force %.1f | nearest O-O %.2f, O..H %.2f, longest bond %.2f"%(x,y,r.min(),q.min(),max(np.linalg.norm(X[1::3]-O,axis=1).max(),np.linalg.norm(X[2::3]-O,axis=1).max())))
