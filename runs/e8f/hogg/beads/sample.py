"""One long run at T with five beads for the electrons, 0.5 fs; every 40 fs the
energies every other choice would have given that same ring, for reweighting."""
from rp import *
T,ps,seed=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]); base=Ring(8,T,"lone",5); others=[(c,q) for c in("lone","charges") for q in(1,3,5,9)]+[("lone",32)]
rs=[Ring(8,T,c,q) for c,q in others]; ev=jax.jit(lambda R:jnp.array([[r.Vc(R)+r.Ve(R),r.est(R)[0]] for r in rs]))
st=base.begin(np.load("../surf/d8.npz")["R"][seed*50+30],seed); key=jax.random.PRNGKey(seed); out=[]; t=time.time()
for i in range(int(ps*25)+100):
    key,k=jax.random.split(key); st=base.run(st,k,80)
    if i>=100: out.append(np.array(ev(st[0])))
    if i%250==249: np.save(f"s-{T:.0f}-{seed}.npy",np.array(out)); print(i,round(time.time()-t),flush=True)
np.save(f"s-{T:.0f}-{seed}.npy",np.array(out)); print("done",flush=True)
