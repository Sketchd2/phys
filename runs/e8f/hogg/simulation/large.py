"""The engine's large network, tried out. Each atom's surroundings as a density in harmonics to l=3, C channels; products of up to three of those densities by way of pairs; what comes of them, a number and
an arrow a channel, goes along to the neighbours once; energies off both rounds."""
import numpy as np, jax, jax.numpy as jnp, os
C=int(os.environ.get("CH","32")); N=8; RC=float(os.environ.get("RC","6.5")); HR=int(os.environ.get("HR","32")); LM=3; HM=16
def ylm_np(u):
    x,y,z=u[...,0],u[...,1],u[...,2]; a=3**.5; b=15**.5
    return np.concatenate([np.ones(x.shape+(1,)),a*u,np.stack([b*x*y,b*y*z,5**.5/2*(3*z*z-1),b*x*z,b/2*(x*x-y*y)],-1),np.stack([(35/8)**.5*y*(3*x*x-y*y),105**.5*x*y*z,(21/8)**.5*y*(5*z*z-1),7**.5/2*z*(5*z*z-3),(21/8)**.5*x*(5*z*z-1),105**.5/2*z*(x*x-y*y),(35/8)**.5*x*(x*x-3*y*y)],-1)],-1)
# couplings: the mean over the sphere of three harmonics, scaled so that a coupling keeps a unit size
t,w=np.polynomial.legendre.leggauss(8); ph=np.arange(16)*2*np.pi/16; ct,p_=np.meshgrid(t,ph,indexing="ij"); st=np.sqrt(1-ct**2); U=np.stack([st*np.cos(p_),st*np.sin(p_),ct],-1).reshape(-1,3); W=np.repeat(w/2/16,16); Yq=ylm_np(U); G=np.einsum("q,qa,qb,qc->abc",W,Yq,Yq,Yq); G[abs(G)<1e-12]=0
sl=[slice(l*l,(l+1)**2) for l in range(4)]
def table(outs,ins1,ins2,sym):
    T=[]
    for l in outs:
        for a in ins1:
            for b in ins2:
                if sym and b<a: continue
                g=G[sl[a],sl[b],sl[l]]
                if (a+b+l)%2 or not abs(g).any(): continue
                T.append((a,b,l,jnp.array(g/np.sqrt((g**2).sum()/(2*l+1)),jnp.float32)))
    return T
PAIR=table(range(4),range(4),range(4),True); LAST=table((0,1),range(4),range(4),False); MSG=table(range(4),range(4),(0,1),False)
def init(key,avg):
    k=iter(jax.random.split(key,40)); n=lambda *s:jax.random.normal(next(k),s); p={}
    p["emb"]=n(2,C)
    for t,(np_,) in enumerate(((4,),(len(MSG),))):
        p.update({f"r{t}a":n(N,HR)/N**.5*2,f"r{t}b":n(HR,HR)/HR**.5,f"r{t}c":n(HR,np_*C)/HR**.5,f"mix{t}":n(np_,C,C)/C**.5,f"pre{t}":n(4,C,C)/C**.5,f"pr{t}":n(2,len(PAIR),C)/len(PAIR)**.5,f"m1{t}":n(2,2,C)/3**.5,f"m2{t}":n(2,2,C)/3**.5,f"m3{t}":n(2,len(LAST),C)/6**.5/3**.5,f"up{t}":n(2,C,C)/C**.5,f"sk{t}":n(2,2,C,C)/C**.5})
    p["o1"]=jnp.zeros((C,)); p["o2a"]=n(C,HM)/C**.5; p["o2b"]=jnp.zeros((HM,)); p["e0"]=jnp.zeros(2); p["avg"]=jnp.array(avg,jnp.float32); return p
def ylm(u):
    x,y,z=u[:,0],u[:,1],u[:,2]; a=3**.5; b=15**.5
    return jnp.stack([jnp.ones_like(x),a*x,a*y,a*z,b*x*y,b*y*z,5**.5/2*(3*z*z-1),b*x*z,b/2*(x*x-y*y),(35/8)**.5*y*(3*x*x-y*y),105**.5*x*y*z,(21/8)**.5*y*(5*z*z-1),7**.5/2*z*(5*z*z-3),(21/8)**.5*x*(5*z*z-1),105**.5/2*z*(x*x-y*y),(35/8)**.5*x*(x*x-3*y*y)],1)
def energy(p,r,i,j,S,L,kind,n):
    g=lambda x:jax.nn.silu(x)*1.6765; d=r[j]+S*L-r[i]; s=jnp.sqrt((d**2).sum(-1)+1e-12); t=jnp.clip(s/RC,1e-3,1.); u=d/s[:,None]; cut=1-10*t**3+15*t**4-6*t**5
    B=jnp.sin(jnp.pi*jnp.arange(1,N+1)*t[:,None])/t[:,None]*cut[:,None]*2**.5/3; Y=ylm(u); h=None; e=p["e0"][kind].sum()
    for q in (0,1):
        R=g(g(B@p[f"r{q}a"])@p[f"r{q}b"])@p[f"r{q}c"]; R=(R*cut[:,None]).reshape(len(i),-1,C)
        if q==0: A=[jax.ops.segment_sum((R[:,l]*p["emb"][kind[j]])[:,:,None]*Y[:,None,sl[l]],i,n)/p["avg"] for l in range(4)]; A=[jnp.einsum("acm,cd->adm",A[l],p["mix0"][l]) for l in range(4)]
        else:
            A=[0.]*4
            for c,(a,b,l,cg) in enumerate(MSG):
                hj=h[b][j]; v=jnp.einsum("ea,ecb,abm->ecm",Y[:,sl[a]],hj,cg)*R[:,c][:,:,None]; A[l]=A[l]+jnp.einsum("acm,cd->adm",jax.ops.segment_sum(v,i,n)/p["avg"],p["mix1"][c])
        D=[jnp.einsum("acm,cd->adm",A[l],p[f"pre{q}"][l]) for l in range(4)]; P=[0.]*4
        for c,(a,b,l,cg) in enumerate(PAIR): P[l]=P[l]+p[f"pr{q}"][kind,c][:,:,None]*jnp.einsum("xca,xcb,abm->xcm",A[a],A[b],cg)
        M=[p[f"m1{q}"][kind,l][:,:,None]*A[l]+p[f"m2{q}"][kind,l][:,:,None]*P[l] for l in (0,1)]
        for c,(a,b,l,cg) in enumerate(LAST): M[l]=M[l]+p[f"m3{q}"][kind,c][:,:,None]*jnp.einsum("xca,xcb,abm->xcm",P[a],D[b],cg)
        new=[jnp.einsum("acm,cd->adm",M[l],p[f"up{q}"][l]) for l in (0,1)]
        if q: new=[new[l]+jnp.einsum("acm,acd->adm",h[l],p["sk1"][kind,l]) for l in (0,1)]
        h=new
        e=e+(h[0][:,:,0]@p["o1"]).sum() if q==0 else e+(g(h[0][:,:,0]@p["o2a"])@p["o2b"]).sum()
    return e
