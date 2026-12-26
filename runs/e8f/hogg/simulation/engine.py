"""The learned surface as the engine reads it (`src/learned/mod.rs`): its three parts in one file, in atomic units.
    engine.py STUDENT.npz LONE_RESULTS OUT.surface
The student (`student.py` with FAR=1) is taught what is between molecules less `smooth`, so the engine adds that back and nothing else."""
import sys,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+"/../surface",H+"/../surface/hundred"]
from lone import *; import truth
B=0.529177210903; HA=627.509474; AMU=1822.888486; Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2)))
def waves(L,w):
    n=int(np.sqrt(-2*np.log(1e-9))/w*L/(2*np.pi)); r=np.arange(-n,n+1); v=np.array(np.meshgrid(r,r,r,indexing="ij")).reshape(3,-1).T
    k=2*np.pi*v[[tuple(x)>(0,0,0) for x in v]]/L; return jnp.array(k[(k**2).sum(1)<=-2*np.log(1e-9)/w**2])
def smooth(q,L,w,ke=truth.KE):
    """The far part: charges q (a molecule's, repeated), Gaussians of joint width w. Same function as `far.rs`; A and kcal/mol unless ke says else."""
    k=waves(L,w); k2=(k**2).sum(1); g=ke*4*np.pi/L**3*jnp.exp(-k2*w*w/2)/k2; q=jnp.array(q)
    def f(R): Q=jnp.tile(q,len(R)//len(q)); p=R@k.T; return (g*((Q@jnp.cos(p))**2+(Q@jnp.sin(p))**2)).sum()
    return f
def write(out,p,rc,width,l,e0,shape,edges=(0.72,1.45,400.0),walls=(2.3,1.35,1.35,1.55),stiff=100.0):
    """p: the student's numbers, energies in kcal/mol; l: `Lone`. Kinds 0 and 1 are oxygen and hydrogen."""
    from lone import R0,A,T0
    n,m,h=p["mix"].shape[2]//2,p["mix"].shape[3],p["a"].shape[2]; c=np.array(l.c).copy(); c[l.W.index((0,0,0))]-=e0
    v=[("elements",[8,1]),("molecule",[0,1,1]),("masses",np.array(truth.MASS)*AMU),("sizes",[n,m,h]),("reach",[rc/B]),("mix",p["mix"]),("mean",p["mu"]),("spread",p["sd"]),("first",p["a"]),("first-shift",p["d"]),("second",p["b"]),("second-shift",p["e"]),
       ("last",np.array(p["c"],float)*10/HA),("rest",np.array(p["e0"],float)/HA),("shape",np.array(shape)/B),("own-morse",[A*B,R0/B,np.cos(T0)]),("own-words",l.W),("own-numbers",c/HA),("own-edges",[edges[0]/B,edges[1]/B,edges[2]*B*B/HA]),("charges",[-2*Q0,Q0,Q0]),("width",[width/B]),("walls",np.array(walls)/B),("wall-spring",[stiff*B*B/HA])]
    with open(out,"w") as f:
        f.write("surface 1\n")
        for k,x in v: x=np.asarray(x).reshape(-1); f.write(f"{k} {len(x)}\n"+" ".join("%.9g"%y if x.dtype==np.float32 else repr(float(y)) for y in x)+"\n")
def rest(l):
    x=jnp.array([[0.,0,0],[.97,0,0],[-.2424,.9392,0]]); g=jax.jit(jax.grad(lambda x:basis(x,l.W)@jnp.array(l.c)))
    for _ in range(4000): x=x-2e-4*g(x)
    return np.array(x-x[0])
def lone(res): A_,Q=load(res); return Lone(sorted(A_),A_,Q,9),float(min(q[0] for q in Q.values()))
if __name__=="__main__":
    z=dict(np.load(sys.argv[1])); l,e0=lone(sys.argv[2]); write(sys.argv[3],z,float(z["rc"]),float(z["width"]),l,e0,rest(l)); print(sys.argv[3],os.path.getsize(sys.argv[3]),"bytes")
