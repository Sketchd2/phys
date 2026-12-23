import sys,time,numpy as np,jax,jax.numpy as jnp
from truth import *
side=int(sys.argv[1]); chains=int(sys.argv[2]); keep=int(sys.argv[3]); seed=int(sys.argv[4]); temps=[float(t) for t in sys.argv[5].split(",")]
nw=side**3; L=side*L0; e=make(nw,L); run,g=runner(e,nw); E=jax.jit(e); rng=np.random.default_rng(seed); Rs=[];Es=[];Fs=[];Ts=[]
t0=time.time()
for c in range(chains):
    T=temps[c%len(temps)]; R=jnp.array(start(side,L,rng)); st=(R,jnp.zeros_like(R),-g(R)); key=jax.random.PRNGKey(seed*1000+c)
    # relax the start, then heat
    for _ in range(300):
        F=-g(st[0]); st=(st[0]+jnp.clip(F*2e-4,-0.02,0.02),st[1],F)
    for i in range(40+keep):
        key,k=jax.random.split(key); st=run(st,k,KB*(T if i>=20 else 500.0))
        if i>=40: Rs.append(np.array(st[0]));Fs.append(np.array(st[2]));Es.append(float(E(st[0])));Ts.append(T)
    print(c,T,"E/water",np.mean(Es[-keep:])/nw,round(time.time()-t0),"s",flush=True)
np.savez(sys.argv[6],R=np.array(Rs),E=np.array(Es),F=np.array(Fs),T=np.array(Ts),L=L)
