"""The same liquid by ordinary dynamics: how long until its energy forgets?"""
import sys; from truth import *; import time
T,minutes=float(sys.argv[1]),float(sys.argv[2]); nw,L=8,2*L0; e=make(nw,L); run,g=runner(e,nw,gamma=0.01); E=jax.jit(e); m=jnp.array(np.tile(MASS,nw))[:,None]
def step(st,key):
    R,V,F=st; c=jnp.exp(-.005); V=V+.25*F/m*ACC; R=R+.25*V; V=c*V+jnp.sqrt((1-c*c)*KB*T*ACC/m)*jax.random.normal(key,V.shape); R=R+.25*V; F=-g(R); return (R,V+.25*F/m*ACC,F),None
r=jax.jit(lambda s,k:jax.lax.scan(step,s,jax.random.split(k,40))[0]); R=jnp.array(np.load("../surf/t8.npz")["R"][3]); s=(R,jnp.zeros_like(R),-g(R)); key=jax.random.PRNGKey(0); u=[]; t=time.time()
while time.time()-t<minutes*60: key,k=jax.random.split(key); s=r(s,k); u.append(float(E(s[0]))/nw)
u=np.array(u[250:]); x=u-u.mean(); f=np.fft.rfft(x,2*len(x)); c=np.fft.irfft(f*np.conj(f))[:len(x)]; c/=c[0]; ti=1.
for i in range(1,len(x)):
    ti+=2*c[i]
    if i>5*ti: break
np.save(f"md-{T:.0f}.npy",u); print(f"dynamics T {T:.0f}: {len(u)*.02:.0f} ps, forgets in {ti*.02:.2f} ps = {ti*10:.0f} solves at 2 fs, U {u.mean():.3f} +- {u.std()*(ti/len(u))**.5:.3f}, sd {u.std():.3f}",flush=True)
