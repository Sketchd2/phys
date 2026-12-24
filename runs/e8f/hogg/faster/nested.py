"""Arrangements proposed by a long run on a cheap, wrong surface; each accepted
or refused by one exact energy. The answer is the exact liquid's whatever the
surface. How many exact energies does an independent sample cost?"""
import sys,pickle; from learn import *
name,tau,T,minutes,seed=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); nw,L=8,2*L0; kT=KB*T
mode,M,Ps,w=pickle.load(open(name+".pkl","rb")); s=Surface(mode,M); s.P=[jnp.array(p) for p in Ps]; s.w=jnp.array(w)
cheap=s.energy(nw,L); ex=jax.jit(make(nw,L)); g=jax.value_and_grad(cheap); m=jnp.array(np.tile(MASS,nw))[:,None]; dt=.5; n=100
def leap(st,_):
    R,V,U,G=st; V=V-.5*dt*G/m*ACC; R=R+dt*V; U,G=g(R); return (R,V-.5*dt*G/m*ACC,U,G),None
@jax.jit
def sub(R,U,G,key):   # 50 fs on the cheap surface, exact for it
    k1,k2=jax.random.split(key); V=jnp.sqrt(kT*ACC/m)*jax.random.normal(k1,R.shape); ke=lambda V:(m*V**2).sum()/2/ACC
    (R2,V2,U2,G2),_=jax.lax.scan(leap,(R,V,U,G),None,length=n); ok=jnp.log(jax.random.uniform(k2))<-(U2+ke(V2)-U-ke(V))/kT
    return jnp.where(ok,R2,R),jnp.where(ok,U2,U),jnp.where(ok,G2,G),ok
key=jax.random.PRNGKey(seed); R=jnp.array(load("../surf/t8.npz")[2][seed]); U,G=jax.jit(g)(R); E=float(ex(R)); k=max(1,round(tau*1000/50)); u=[];acc=[];inn=[]; t=time.time(); rng=np.random.default_rng(seed)
while time.time()-t<minutes*60:
    r,uu,gg=R,U,G
    for _ in range(k): key,q=jax.random.split(key); r,uu,gg,ok=sub(r,uu,gg,q); inn.append(bool(ok))
    e=float(ex(r)); a=np.log(rng.random())<-((e-float(uu))-(E-float(U)))/kT
    if a: R,U,G,E=r,uu,gg,e
    acc.append(a); u.append(E/nw)
    if len(u)%50==0: np.save(f"n-{name}-{tau}-{T:.0f}.npy",np.array(u))
u=np.array(u[len(u)//10:])
def iat(x):
    x=x-x.mean(); f=np.fft.rfft(x,2*len(x)); c=np.fft.irfft(f*np.conj(f))[:len(x)]; c/=c[0]; t_=1.0
    for i in range(1,len(x)):
        t_+=2*c[i]
        if i>5*t_: break
    return t_
if __name__=="__main__": ti=iat(u); print(f"{name} {tau} ps T {T:.0f}: {len(u)} energies, taken {np.mean(acc):.2f} (inner {np.mean(inn):.2f}), exact energies an independent sample {ti:.1f}, U {u.mean():.3f} +- {u.std()*(ti/len(u))**.5:.3f}",flush=True)
