"""A cheap surface about as wrong as the pilot's: how wrong on boxes it never saw?"""
import pickle; from learn import *
d8,t8=load("../surf/d8.npz"),load("../surf/t8.npz")
R=d8[2]; Tn=np.load("../surf/d8.npz")["T"]
for n,M in ((3,60),(6,100),(12,100)):
    s=Surface("sr",M).fit([load("../surf/d8.npz",n)]); g=jax.jit(jax.value_and_grad(s.energy(8,2*L0))); d=[]
    for X,E in zip(t8[2],t8[3]): d.append(float(g(jnp.array(X))[0])-E)
    d=np.array(d); x=jnp.array(t8[2][0]); g(x); t=time.time(); [g(x)[0].block_until_ready() for _ in range(20)]
    print(n,M,"box error sd %.2f mean %.2f kcal/mol, %.1f ms a force"%(d.std(),d.mean(),(time.time()-t)*50),flush=True); pickle.dump((s.mode,s.M,[np.array(p) for p in s.P],np.array(s.w)),open(f"s{n}.pkl","wb"))
