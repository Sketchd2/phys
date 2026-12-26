"""A small network taught by the large one, whose answers are free: how much of the large one does it keep, and what does it cost?
Each atom sees its neighbours as a density: radial functions times spherical harmonics to l = 3, a channel for every neighbour's
element, mixed by learned weights; the turning-proof products of that density (its power spectrum) go through two dense
layers. One pass over the neighbours, no messages: nothing in it but sums, products and one smooth function, so it is
also the plainest thing to write for a card.
    student.py TEACHER OUT TRAIN.npz... -- TEST.npz...      (files from ring.py)    env: HID, NMAX, MIX, RC, STEPS, FRAMES"""
import os,sys,time,functools; from ring import *
import jax,jax.numpy as jnp
HID,NMAX,MIX,RC,STEPS,FRAMES=(f(os.environ.get(k,d)) for k,d,f in (("HID","64",int),("NMAX","8",int),("MIX","12",int),("RC","5.0",float),("STEPS","4000",int),("FRAMES","1000",int)))
def harmonics(u):
    x,y,z=u[...,0],u[...,1],u[...,2]; a=3**.5; b=15**.5
    return [jnp.ones(x.shape+(1,)),a*u,jnp.stack([b*x*y,b*y*z,5**.5/2*(3*z*z-1),b*x*z,b/2*(x*x-y*y)],-1),
            jnp.stack([(35/8)**.5*y*(3*x*x-y*y),105**.5*x*y*z,(21/8)**.5*y*(5*z*z-1),7**.5/2*z*(5*z*z-3),(21/8)**.5*x*(5*z*z-1),105**.5/2*z*(x*x-y*y),(35/8)**.5*x*(x*x-3*y*y)],-1)]
def init(key):
    k=jax.random.split(key,12); D=4*MIX*(MIX+1)//2; w=lambda i,a,b:jax.random.normal(k[i],(2,a,b))/a**.5
    return dict(mix=jax.random.normal(k[0],(2,4,2*NMAX,MIX))/NMAX**.5,a=w(1,D,HID),b=w(2,HID,HID),c=w(3,HID,1)*0,d=jnp.zeros((2,1,HID)),e=jnp.zeros((2,1,HID)),e0=jnp.zeros(2),mu=jnp.zeros((2,D)),sd=jnp.ones((2,D)))
IU=np.triu_indices(MIX)
def features(p,r,i,j,S,L,kind,n):
    """r (n,3), edges i<-j with image S; kind 0 O, 1 H. Edges past the reach count nothing."""
    d=r[j]+S*L-r[i]; s=jnp.sqrt((d**2).sum(-1)+1e-12); t=jnp.clip(s/RC,1e-3,1.); u=d/s[:,None]; cut=(1-t)**3*(1+3*t+6*t*t)
    B=jnp.sin(jnp.pi*jnp.arange(1,NMAX+1)*t[:,None])/t[:,None]*cut[:,None]; q=jnp.concatenate([B*(kind[j]==0)[:,None],B*(kind[j]==1)[:,None]],1); f=[]
    for l,Y in enumerate(harmonics(u)):
        c=jax.ops.segment_sum(q[:,:,None]*Y[:,None,:],i,n); c=jnp.einsum("anm,axn->axm",c,jnp.swapaxes(p["mix"][kind,l],1,2)); f.append(jnp.einsum("axm,aym->axy",c,c)[:,IU[0],IU[1]]/(2*l+1))
    return jnp.concatenate(f,1)
def energy(p,r,i,j,S,L,kind,n):
    x=(features(p,r,i,j,S,L,kind,n)-p["mu"][kind])/p["sd"][kind]; g=jax.nn.silu; h=lambda x,w,b:jnp.einsum("ax,axh->ah",x,w[kind])+b[kind,0]
    x=g(h(x,p["a"],p["d"])); x=x+g(h(x,p["b"],p["e"])); return (jnp.einsum("ax,axh->a",x,p["c"][kind])*10+p["e0"][kind]).sum()
def edges(x,L,cap=None):
    n=len(x); d=x[None]-x[:,None]; w=np.round(d/L); d=d-L*w; T=np.array(np.meshgrid(*[np.arange(-1,2)]*3,indexing="ij")).reshape(3,-1).T
    k=np.argwhere(((d[:,:,None]+L*T)**2).sum(-1)<RC**2); k=k[(k[:,0]!=k[:,1])|(k[:,2]!=13)]; S=T[k[:,2]]-w[k[:,0],k[:,1]]; return k[:,0],k[:,1],S
def pad(e,cap): i,j,S=e; m=cap-len(i); assert m>=0,(len(i),cap); return np.pad(i,(0,m)),np.pad(j,(0,m)),np.pad(S,((0,m),(0,0)),constant_values=50)
def frames(teacher,files,most,rng):
    o=[]
    for f in files:
        z=np.load(f); Y=z["Y"]; L=float(z["L"]); n=Y.shape[3]; Y=Y.reshape(-1,n,3); Y=Y[np.sort(rng.permutation(len(Y))[:most])]
        for a in range(0,len(Y),16): e,g=teacher(Y[a:a+16],L); o+=[(x,L,ee,ff,n) for x,ee,ff in zip(Y[a:a+16],e,g)]
    return o
def pack(fr):
    n=max(f[4] for f in fr); E=[edges(f[0],f[1]) for f in fr]; cap=max(len(e[0]) for e in E); P=[pad(e,cap) for e in E]; assert all(f[4]==n for f in fr),"one size of box at a time"
    return tuple(map(jnp.array,(np.array([f[0] for f in fr],np.float32),*(np.array([p[k] for p in P]) for k in range(3)),np.array([f[1] for f in fr],np.float32),np.array([f[2] for f in fr],np.float32),np.array([f[3] for f in fr],np.float32))))
if __name__=="__main__":
    jax.config.update("jax_enable_x64",False); a=sys.argv[3:]; c=a.index("--"); tr,te=a[:c],a[c+1:]; T=Net(sys.argv[1]); rng=np.random.default_rng(1); t0=time.time()
    D=pack(frames(T,tr,FRAMES//len(tr),rng)); tests=[(os.path.basename(f),pack(frames(T,[f],60,rng))) for f in te]; n=D[0].shape[1]; kind=lambda n:jnp.array((np.arange(n)%3>0).astype(int)); print(len(D[0]),"frames taught,",D[1].shape[1],"edges at most;",round(time.time()-t0),"s to ask the teacher",flush=True)
    p=init(jax.random.PRNGKey(0)); X=np.concatenate([np.array(jax.vmap(lambda r,i,j,S,L:features(p,r,i,j,S,L,kind(n),n))(*[d[:200] for d in D[:5]]))]); K=np.array(kind(n)); X=X.reshape(-1,n,X.shape[-1])
    p["mu"]=jnp.array([X[:,K==k].reshape(-1,X.shape[-1]).mean(0) for k in(0,1)]); p["sd"]=jnp.array([X[:,K==k].reshape(-1,X.shape[-1]).std(0)+1e-3 for k in(0,1)]); p["e0"]=jnp.full(2,float(D[5].mean())/n)
    fixed=("mu","sd")
    def predict(p,D,n): f=jax.vmap(lambda r,i,j,S,L:jax.value_and_grad(energy,1)(p,r,i,j,S,L,kind(n),n))(*D[:5]); return f[0],-f[1]
    def loss(p,D): e,f=predict(p,D,n); return ((f-D[6])**2).mean()+30*(((e-D[5])/n)**2).mean()
    @jax.jit
    def step(p,m,v,t,D,lr):
        l,g=jax.value_and_grad(loss)(p,D); m=jax.tree.map(lambda a,b:.9*a+.1*b,m,g); v=jax.tree.map(lambda a,b:.99*a+.01*b*b,v,g); q=jax.tree.map(lambda x,a,b:x-lr*(a/(1-.9**t))/(jnp.sqrt(b/(1-.99**t))+1e-6),p,m,v); return {k:p[k] if k in fixed else q[k] for k in p},m,v,l
    m=jax.tree.map(jnp.zeros_like,p); v=m; t0=time.time()
    for s in range(1,STEPS+1):
        k=rng.integers(len(D[0]),size=4); p,m,v,l=step(p,m,v,float(s),tuple(d[k] for d in D),3e-3*.5*(1+np.cos(np.pi*s/STEPS))+1e-6)
        if s in (200,1000) or s%2000==0: print(s,"loss %.3f"%float(l),round(time.time()-t0),"s",flush=True)
    for name,d in tests:
        nn=d[0].shape[1]; e,f=predict(p,d,nn); de=np.array(e-d[5])/EV*1000/nn; print(f"{name}: force off by {float(jnp.sqrt(((f-d[6])**2).mean()))/EV*1000:.0f} of {float(jnp.sqrt((d[6]**2).mean()))/EV*1000:.0f} meV/A, energy {de.mean():+.2f}, scatter {de.std():.2f} meV an atom")
    g=jax.jit(jax.vmap(lambda r,i,j,S,L:jax.value_and_grad(energy,1)(p,r,i,j,S,L,kind(nn),nn))); g(*d[:5])[1].block_until_ready(); t=[]
    while sum(t)<2: c=time.time(); g(*d[:5])[1].block_until_ready(); t.append(time.time()-c)
    W=sum(int(np.prod(x.shape)) for x in jax.tree.leaves(p)); fl=jax.jit(jax.vmap(lambda r,i,j,S,L:jax.value_and_grad(energy,1)(p,r,i,j,S,L,kind(nn),nn))).lower(*d[:5]).compile().cost_analysis(); fl=fl[0] if isinstance(fl,list) else fl
    N=d[0].shape[0]*nn; print(f"HID {HID} NMAX {NMAX} MIX {MIX} reach {RC}: {W} numbers; {1e6*np.median(t)/N:.1f} us an atom on this processor, {fl['flops']/N/1e6:.3f} Mflop an atom"); np.savez(sys.argv[2],**{k:np.array(x) for k,x in p.items()},rc=RC)
