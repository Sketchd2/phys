"""The taught network moving the water (`ring.py`'s motion): does it hold together, does its liquid agree with the teacher's, and what
does a picosecond cost from end to end?   student_run.py STUDENT.npz LONE_RESULTS OUT T:RHO:NW:COPIES:PS..."""
import os,sys; import student as s; from ring import *
class Taught:
    def __init__(t,f):
        z=np.load(f); s.RC=float(z["rc"]); t.p={k:jnp.array(z[k],jnp.float32) for k in z.files if k!="rc"}; s.NMAX=t.p["mix"].shape[2]//2; s.MIX=t.p["mix"].shape[3]; s.IU=np.triu_indices(s.MIX); t.edges=0; t.g={}; t.cap=0
        a=np.arange(-1,2); t.T=np.array(np.meshgrid(a,a,a,indexing="ij")).reshape(3,-1).T.astype(np.float32)
    def __call__(t,X,L):
        """All the copies as one set of atoms; the list of pairs is padded so that the compiled code is used again."""
        b,n,_=X.shape; x=np.asarray(X,np.float32); d=x[:,None]-x[:,:,None]; w=np.round(d/L); d=d-np.float32(L)*w
        near=(np.abs(d)+0*d); q=np.argwhere((((d[:,:,:,None]+np.float32(L)*t.T)**2).sum(-1))<s.RC**2) if L<4*s.RC else None
        q=q[(q[:,1]!=q[:,2])|(q[:,3]!=13)]; i,j=q[:,0]*n+q[:,1],q[:,0]*n+q[:,2]; S=t.T[q[:,3]]-w[q[:,0],q[:,1],q[:,2]]; t.edges=len(q)/(b*n)
        if len(q)>t.cap: t.cap=int(1.15*len(q)); t.g={}
        if (b,n) not in t.g:
            K=jnp.array((np.arange(b*n)%n%3>0).astype(int)); B=jnp.array(np.repeat(np.arange(b),n))
            def f(r,i,j,S,L): e=t.atoms(r,i,j,S,L,K,b*n); return e.sum(),jax.ops.segment_sum(e,B,b)
            t.g[b,n]=jax.jit(jax.value_and_grad(f,has_aux=True))
        i,j,S=s.pad((i,j,S),t.cap); (_,e),g=t.g[b,n](jnp.array(x.reshape(-1,3)),i,j,jnp.array(S,jnp.float32),jnp.float32(L)); return np.array(e,float),-np.array(g,float).reshape(b,n,3)
    def atoms(t,r,i,j,S,L,K,n):
        p=t.p; x=(s.features(p,r,i,j,S,L,K,n)-p["mu"][K])/p["sd"][K]; g=jax.nn.silu; h=lambda x,w,b:jnp.einsum("ax,axh->ah",x,w[K])+b[K,0]; x=g(h(x,p["a"],p["d"])); x=x+g(h(x,p["b"],p["e"])); return jnp.einsum("ax,axh->a",x,p["c"][K])*10+p["e0"][K]
if __name__=="__main__":
    net,mol=Taught(sys.argv[1]),own(sys.argv[2]); os.makedirs(sys.argv[3],exist_ok=True)
    for a in sys.argv[4:]:
        T,rho,nw,b,ps=map(float,a.split(":")); o=go(net,mol,T,rho,int(nw),int(b),ps,seed=3); e=(o["net"]+o["known"]).mean(2)/nw; c=e.mean(0); print("   by copy "+" ".join("%.3f"%v for v in c)); np.savez(f"{sys.argv[3]}/x-{T:.0f}-{rho:.2f}-{nw:.0f}.npz",**o)
