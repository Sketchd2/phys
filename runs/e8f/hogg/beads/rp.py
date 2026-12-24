"""Quantum nuclei as rings of P beads, the energy split into a cheap part taken
on every bead every short step and the rest ("the electrons") taken on fewer
beads (ring-polymer contraction) and at longer steps (RESPA). The stand-in's
water; how few and how long is the question. Units A, fs, kcal/mol, amu."""
import sys,time,json,numpy as np,jax,jax.numpy as jnp
import truth; from truth import *
truth.Q0=0.35; HBAR=15.17871  # fs kcal/mol
P=32
def modes(P):
    if P==1: return np.ones((1,1)),np.zeros(1,int)
    j=np.arange(P); U=np.zeros((P,P)); U[:,0]=1/np.sqrt(P)
    for k in range(1,P//2): U[:,2*k-1]=np.sqrt(2/P)*np.cos(2*np.pi*j*k/P); U[:,2*k]=np.sqrt(2/P)*np.sin(2*np.pi*j*k/P)
    if P%2==0: U[:,P-1]=(-1.0)**j/np.sqrt(P)
    else: k=(P-1)//2; U[:,2*k-1]=np.sqrt(2/P)*np.cos(2*np.pi*j*k/P); U[:,2*k]=np.sqrt(2/P)*np.sin(2*np.pi*j*k/P)
    n=np.array([0]+[(i+1)//2 for i in range(1,P)]); return U,n
U,NU=modes(P); UJ=jnp.array(U)
def contract(q):
    if q==P: return jnp.eye(P)
    V,_=modes(q); return jnp.array(np.sqrt(q/P)*V@U[:,:q].T)   # q x P, q odd
def parts(nw,L,cheap):
    full=make(nw,L); alone=make(nw,L,alone=True); c=alone if cheap=="lone" else make(nw,L,fixed=True)
    return full,c,(lambda R:full(R)-c(R))
class Ring:
    def __init__(s,nw,T,cheap,q,dt=0.5,n=1,g0=0.01):
        s.nw,s.T,s.q,s.dt,s.n=nw,T,q,dt,n; L=round(nw**(1/3))*L0; s.L=L; full,c,e=parts(nw,L,cheap); m=jnp.array(np.tile(MASS,nw))[:,None]; s.m=m
        C=contract(q); w=2*P*KB*T/HBAR*np.sin(np.pi*NU/P); w=jnp.array(w)[:,None,None]
        s.C=C; s.c,s.e,s.full=jax.vmap(c),jax.vmap(e),jax.vmap(full)
        s.Vc=lambda R:s.c(R).sum(); s.Ve=lambda R:P/q*s.e(jnp.einsum("jb,bax->jax",C,R)).sum()
        gc,ge=jax.grad(s.Vc),jax.grad(s.Ve); s.ge=ge
        cos,sin=jnp.cos(w*dt/2),jnp.sin(w*dt/2); sw=jnp.where(w>0,sin/jnp.where(w>0,w,1),dt/2); gam=jnp.where(w>0,2*w,g0); c1=jnp.exp(-gam*dt); c2=jnp.sqrt((1-c1**2)*KB*T*P*ACC/m)
        def inner(st,key):
            R,V,F=st; V=V+.5*dt*F/m; X,Y=UJ.T.reshape(P,P)@R.reshape(P,-1),UJ.T@V.reshape(P,-1); sh=R.shape; X,Y=X.reshape(sh),Y.reshape(sh)
            X,Y=cos*X+sw*Y,cos*Y-w*sin*X; Y=c1*Y+c2*jax.random.normal(key,sh); X,Y=cos*X+sw*Y,cos*Y-w*sin*X
            R,V=(UJ@X.reshape(P,-1)).reshape(sh),(UJ@Y.reshape(P,-1)).reshape(sh); F=-gc(R)*ACC; return (R,V+.5*dt*F/m,F),None
        def outer(st,key):
            R,V,F,G=st; V=V+.5*dt*n*G/m; (R,V,F),_=jax.lax.scan(inner,(R,V,F),jax.random.split(key,n)); G=-ge(R)*ACC; V=V+.5*dt*n*G/m; return (R,V,F,G),None
        s.run=jax.jit(lambda st,key,N:jax.lax.scan(outer,st,jax.random.split(key,N))[0],static_argnums=2); s.gc=gc
        def est(R):
            """Energy a water by the centroid virial estimator, of this contracted system."""
            rc=R.mean(0); D=R-rc; v=s.Vc(R)+s.Ve(R); return (1.5*3*nw*KB*T+(v+.5*(D*(gc(R)+ge(R))).sum())/P)/nw, v/P
        s.est=jax.jit(est)
    def begin(s,R0,seed):
        R=jnp.broadcast_to(jnp.array(R0),(P,)+R0.shape); V=jnp.sqrt(KB*s.T*P*ACC/s.m)*jax.random.normal(jax.random.PRNGKey(seed),R.shape); return (R,V,-s.gc(R)*ACC,-s.ge(R)*ACC)
