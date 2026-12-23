"""Heat of vaporisation and heat capacity of the stand-in's 64-water liquid:
from the stand-in itself, and from the surface learned from it."""
import sys,time
from learn import *
which,T,seed,blocks=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); nw,L=64,4*L0
if which=="truth": e=make(nw,L)
else:
    d,n,mode,M=which.split(","); s=Surface(mode,int(M)).fit([load(d,int(n))]); e=s.energy(nw,L)
R=jnp.array(np.load("t64.npz")["R"][-1 if T>350 else 0]); run,g=runner(e,nw,gamma=0.02); E=jax.jit(e); key=jax.random.PRNGKey(seed)
key,k=jax.random.split(key); V=jax.random.normal(k,R.shape)*jnp.sqrt(KB*T*ACC/jnp.array(np.tile(MASS,nw))[:,None]); st=(R,V,-g(R)); u=[]; t0=time.time()
for i in range(blocks):
    key,k=jax.random.split(key); st=run(st,k,KB*T); u.append(float(E(st[0]))/nw)
    if i==0: print("ms a step",(time.time()-t0)*10,flush=True)
u=np.array(u[blocks//5:]); b=u[:len(u)//5*5].reshape(5,-1).mean(1); print(which,T,"U/water %.3f +- %.3f"%(u.mean(),b.std(ddof=1)/5**.5),"worst drift",round(u[-10:].mean()-u[:10].mean(),3),f"{time.time()-t0:.0f}s",flush=True)
np.save(f"u-{which.replace(',','_')}-{T:.0f}.npy",u); np.save(f"R-{which.replace(',','_')}-{T:.0f}.npy",np.array(st[0]))
