import sys; from learn import *
name,sets,M=sys.argv[1],[x.split(":") for x in sys.argv[2].split(",")],int(sys.argv[3])
t0=time.time(); s=Surface("lr",M).fit([load(d,int(n)) for d,n in sets]); g=jax.jit(jax.value_and_grad(s.energy(64,4*L0))); t=jax.jit(jax.value_and_grad(make(64,4*L0)))
o=[]
for f in ("R-d8.npz_200_lr_300-300.npy","R-d8.npz_200_lr_300-400.npy","R-truth-300.npy","R-truth-400.npy"):
    R=jnp.array(np.load(f)); a,b=g(R),t(R); o.append("%+.3f"%(float(a[0]-b[0])/64))
m,sd,f,F=test(s,load("t64.npz")); print(name,"error at its own 300, 400; the stand-in's 300, 400:",*o,"| 64-water test %+.3f +- %.3f, force %.2f of %.1f"%(m,sd,f,F),f"{time.time()-t0:.0f}s",flush=True)
