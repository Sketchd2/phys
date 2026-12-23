"""The verdict: learn from 8, 15, 30 boxes, test on the ten (300 and 400 K)."""
import sys; from pilot import *
lab,mode=sys.argv[1],sys.argv[2]; drop=sys.argv[3].split(",") if len(sys.argv)>3 else []
W=arrangements(PI+"/boxes.txt"); R=results("../pres"); lonef=lone; L=W["train00"][0]
if lab=="standin":
    truth.Q0=0.35; v=jax.jit(jax.value_and_grad(truth.make(8,L)))
    for k in R: E,G=v(jnp.array(W[k][1])); R[k]=(float(E),-np.array(G))
    LR.make=truth.make; lonef=truth.make(8,L,alone=True)
tr=sorted(k for k in R if k[:2]=="tr"); tr=[tr[i] for i in np.random.default_rng(3).permutation(len(tr))]; tr=[k for k in tr if k not in drop]; te=sorted(k for k in R if k[:2]=="te")
pack=lambda ks:(8,L,np.array([W[k][1] for k in ks]),np.array([R[k][0] for k in ks]),np.array([R[k][1] for k in ks]))
g=jax.jit(jax.grad(lonef)); size=np.sqrt(np.mean([(R[k][1]+np.array(g(jnp.array(W[k][1]))))**2 for k in te]))
for n in (8,15,len(tr)):
    s=LR.Surface(mode,int(os.environ.get("M","300"))).fit([pack(tr[:n])],sE=float(os.environ.get('SE','0.05')),sF=float(os.environ.get('SF','0.3'))); e=jax.jit(jax.value_and_grad(s.energy(8,L))); a=[];f=[]
    for k in te: E,G=e(jnp.array(W[k][1])); a.append((float(E)-R[k][0])/8); f.append(-np.array(G)-R[k][1])
    a=np.array(a); r=lambda x:np.sqrt((np.array(x)**2).mean()); print(os.environ.get("N",""),lab,mode,"boxes",n,"energy off %+.3f +- %.3f, rms %.3f (300 K %.3f, 400 K %.3f); force %.2f of %.1f"%(a.mean(),a.std(ddof=1),r(a),r(a[:5]),r(a[5:]),r(f),size),flush=True)
