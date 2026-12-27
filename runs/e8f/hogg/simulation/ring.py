"""Quantum water on a learned network, many copies at once: what is known (each molecule's own energy, `lone.py`; the charges' long
range; a wall where nothing was ever taught) and the network. The molecule's own energy moves every bead every 0.5 fs;
everything between molecules moves on `q` beads (the ring contracted) every 2 fs (`../beads.md`).
    ring.py MODEL LONE_RESULTS OUT T:RHO:NW:COPIES:PS...
writes OUT/x-T-RHO-NW.npz: the contracted beads every 100 fs of every copy, and each one's network and other energy between molecules."""
import sys,os,time,warnings,numpy as np; warnings.filterwarnings("ignore")
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+"/../surface",H+"/../surface/hundred"]
from lone import *; import truth; truth.Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2))); from truth import MASS,KB,ACC,make,start
import torch
EV=23.0605478; HB=0.0063507799
class Net:
    def __init__(s,path):
        s.m=torch.load(path,map_location="cpu",weights_only=False).float().eval(); [p.requires_grad_(False) for p in s.m.parameters()]; s.r=float(s.m.r_max); s.edges=0
        t=np.arange(-1,2); s.T=torch.tensor(np.array(np.meshgrid(t,t,t,indexing="ij")).reshape(3,-1).T,dtype=torch.float32)
    def __call__(s,X,L,stretch=False):
        """(b,n,3) -> energies in kcal/mol and forces. All pairs and images are looked at: the boxes are small."""
        b,n,_=X.shape; x=torch.tensor(np.asarray(X),dtype=torch.float32); d=x[:,None]-x[:,:,None]; w=torch.round(d/L); d=d-L*w     # d[i,j]=x_j-x_i
        k=torch.nonzero(((d[:,:,:,None]+L*s.T)**2).sum(-1)<s.r**2); k=k[(k[:,1]!=k[:,2])|(k[:,3]!=13)]; u=s.T[k[:,3]]-w[k[:,0],k[:,1],k[:,2]]
        e=torch.stack([k[:,0]*n+k[:,1],k[:,0]*n+k[:,2]]); s.edges=e.shape[1]/(b*n); z=torch.zeros(n,2); z[::3,1]=1; z[1::3,0]=1; z[2::3,0]=1
        D=dict(positions=x.reshape(-1,3),node_attrs=z.repeat(b,1),edge_index=e,shifts=u*L,unit_shifts=u,cell=(torch.eye(3)*L).repeat(b,1),batch=torch.arange(b).repeat_interleave(n),ptr=torch.arange(b+1)*n,head=torch.zeros(b,dtype=torch.long))
        if stretch:      # and the energy's slope against the logarithm of the edge, everything's place growing with it
            o=s.m(D,compute_force=True,compute_stress=True); return o["energy"].detach().numpy().astype(float)*EV,o["forces"].detach().numpy().astype(float).reshape(b,n,3)*EV,np.trace(o["stress"].detach().numpy().astype(float),axis1=1,axis2=2)*L**3*EV
        o=s.m(D,compute_force=True); return o["energy"].detach().numpy().astype(float)*EV,o["forces"].detach().numpy().astype(float).reshape(b,n,3)*EV
def edge(nw,rho): return (nw*18.01528/0.602214076/rho)**(1/3)
def modes(P):
    j=np.arange(P); C=np.zeros((P,P)); C[0]=1/np.sqrt(P)
    for k in range(1,P): C[k]=np.sqrt(2/P)*(np.cos(2*np.pi*j*k/P) if k<P/2 else np.sin(2*np.pi*j*(P-k)/P))
    if P%2==0 and P>1: C[P//2]=(-1.0)**j/np.sqrt(P)
    return C
def contraction(P,q):
    a,b=modes(P),modes(q); k=[0]+[x for i in range(1,(q-1)//2+1) for x in (i,q-i)]; K=[0]+[x for i in range(1,(q-1)//2+1) for x in (i,P-i)]; return np.sqrt(q/P)*b[k].T@a[K]
class Known:
    """What is known between molecules: the charges' long range and the wall (`../surface/hundred/sample.py`)."""
    def __init__(s,nw,L):
        n=3*nw; h=np.arange(n)%3>0; m=np.arange(n)//3; inter=jnp.array(m[:,None]!=m[None]); RC=jnp.array(np.where(h[:,None]&h[None],1.55,np.where(h[:,None]|h[None],1.35,2.3))); t=make(nw,L,charges=True)
        def f(R): d=R[:,None]-R[None]; d=d-L*jnp.round(d/L); r=jnp.sqrt((d**2).sum(-1)+jnp.eye(n)); return t(R)+0.5*jnp.where(inter&(r<RC),100*(RC-r)**2,0).sum()
        s.f=jax.jit(jax.vmap(jax.value_and_grad(f)))
def own(lone_results):
    A_,Q=load(lone_results); l=Lone(sorted(A_),A_,Q,9); c=jnp.array(l.c); e0=float(min(q[0] for q in Q.values()))
    # past the solves' edge (0.75 to 1.45 A) the polynomial goes on as a spring, so that it cannot turn down
    def one(X): a=jnp.linalg.norm(X[1:]-X[0],axis=1); return basis(X,l.W)@c-e0+400*(jnp.maximum(a-1.45,0)**2+jnp.maximum(0.72-a,0)**2).sum()
    return jax.vmap(one)
def go(net,mol,T,rho,nw,b,ps,seed=0,nin=4,q=None,every=50,first=2.0,log=True):
    L=edge(nw,rho); n=3*nw; P=max(1,int(np.ceil(9600/T))); q=q or (3 if T<450 else 1); C=modes(P); K=contraction(P,q); M=np.tile(MASS,nw)[:,None]; rng=np.random.default_rng([seed,int(T),nw]); known=Known(nw,L)
    fast=jax.jit(jax.grad(lambda x:mol(x.reshape(-1,3,3)).sum())); kT=KB*T*ACC*P; w=2*(kT/HB)*np.sin(np.arange(P)*np.pi/P)*1.0; dt=.5; gam=np.where(w>0,2*w,.01); c1=np.exp(-gam*dt)[None,:,None,None]; c2=np.sqrt(1-c1**2)
    cs,sn=np.cos(w*dt/2)[None,:,None,None],np.sin(w*dt/2)[None,:,None,None]; W=np.where(w>0,w,1)[None,:,None,None]; z=(w>0)[None,:,None,None]; up=lambda A,x:np.einsum("kj,bjnx->bknx",A,x,optimize=True)
    # A start of whole molecules turned at random, and eased apart by the known part alone.
    side=int(np.ceil(nw**(1/3)-1e-9)); x=np.stack([start(side,L,rng)[:n] for _ in range(b)])
    for i in range(300): g=np.array(known.f(jnp.array(x))[1]+fast(jnp.array(x)).reshape(b,n,3)); x-=g*np.minimum(1e-3,.03/np.abs(g).max((1,2),keepdims=True))
    X=np.repeat(x[:,None],P,1); V=rng.normal(size=X.shape)*np.sqrt(kT/M)
    def slow():
        y=np.einsum("qj,bjnx->bqnx",K,X).reshape(b*q,n,3); e,g=known.f(jnp.array(y)); a,f=net(y,L); F=(f-np.array(g)).reshape(b,q,n,3); return np.einsum("qj,bqnx->bjnx",K,F)*P/q,y,a,np.array(e)
    F=-np.array(fast(jnp.array(X))).reshape(X.shape); G,*_=slow(); o=[]; t0=time.time(); tn=0; steps=int((ps+first)*1000/dt/nin)
    for i in range(steps):
        hot=i*dt*nin<500; cl=lambda f:np.clip(f,-60,60) if hot else f
        V+=.5*nin*dt*cl(G)/M*ACC
        for _ in range(nin):
            V+=.5*dt*cl(F)/M*ACC; A,B_=up(C,X),up(C,V); A,B_=A*cs+np.where(z,sn/W,dt/2)*B_,B_*cs-np.where(z,W*sn,0)*A; B_=c1*B_+c2*np.sqrt(kT/M)*rng.normal(size=X.shape); A,B_=A*cs+np.where(z,sn/W,dt/2)*B_,B_*cs-np.where(z,W*sn,0)*A
            X,V=up(C.T,A),up(C.T,B_); F=-np.array(fast(jnp.array(X))).reshape(X.shape); V+=.5*dt*cl(F)/M*ACC
        c=time.time(); G,y,a,e=slow(); tn+=time.time()-c; V+=.5*nin*dt*cl(G)/M*ACC
        if i%every==every-1 and i*dt*nin>=first*1000: o.append((y.reshape(b,q,n,3).astype(np.float32),a.reshape(b,q),e.reshape(b,q)))
    Y,a,e=map(np.array,zip(*o)); r=np.linalg.norm(Y.reshape(-1,3,3)[:,1:]-Y.reshape(-1,3,3)[:,:1],axis=-1)
    if log: print(f"{T:.0f} K {rho:.2f} {nw} waters x {b} copies, {P} beads, {q} for the network: energy between {(a+e).mean()/nw:.3f} kcal/mol a water, bonds to {r.max():.2f}; {1e3*(time.time()-t0)/steps:.0f} ms a step of {nin*dt:.0f} fs, network and known part {1e3*tn/steps:.0f}; {net.edges:.0f} neighbours",flush=True)
    return dict(Y=Y,net=a,known=e,L=L,T=T,rho=rho)
if __name__=="__main__":
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS","1"))); net,mol=Net(sys.argv[1]),own(sys.argv[2]); os.makedirs(sys.argv[3],exist_ok=True)
    for a in sys.argv[4:]:
        T,rho,nw,b,ps=map(float,a.split(":")); np.savez(f"{sys.argv[3]}/x-{T:.0f}-{rho:.2f}-{nw:.0f}.npz",**go(net,mol,T,rho,int(nw),int(b),ps,seed=int(os.environ.get("SEED","0"))))
