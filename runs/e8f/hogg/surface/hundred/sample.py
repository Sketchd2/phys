"""Where the nuclei of the hundred boxes are (`../../cheaper.md`): 8 waters each, moved on the network taught by the
pilot's forty boxes, at a spread of temperatures and densities, with the nuclei quantum. It only says where the nuclei
are; the energies that are learned are the electrons'.

    sample.py MODEL OUTDIR PART OF

The energy moved on: each molecule's own bonds (the stand-in's, on every bead: the pilot's polynomial was not fitted as
far as a quantum bond reaches), and on the beads' mean the charges' long range, the network, and a wall that keeps
different molecules' atoms from meeting, which nothing in the pilot's boxes taught. One bead, drawn at random, is kept."""
import sys,os,itertools,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/..")
import truth; from truth import *
import torch; torch.set_num_threads(1)
from mace.calculators import MACECalculator
from ase import Atoms
B=0.529177210903; KC=23.0605478
truth.Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2)))
NW=8; N=24; M=np.tile(MASS,NW)[:,None]; SYM=["O","H","H"]*NW
hbar=0.0063507799  # amu A^2/fs
def plan(rng):
    """100 conditions, laid out so that any first few cover the whole: (kind, T, density g/cm3)."""
    kinds=(["liquid"]*5+["thin"]*2+["liquid"]+["ice"]+["liquid"]*2+["thin"]+["liquid"]*2+["thin"]+["liquid"]*3+["thin"]+["ice"]+["liquid"]*2+["thin"]*2+["liquid"])*4
    g=(1+5**.5)/2; out=[]; c={"liquid":0,"thin":0,"ice":0}
    for k in kinds:
        i=c[k]; c[k]+=1; a,b=(0.5+i/g)%1,(0.5+i*(2**.5))%1
        if k=="liquid": out.append((k,240*(700/240)**a,0.80+0.35*b))
        if k=="thin": out.append((k,300*(1000/300)**a,0.08*(10)**b))
        if k=="ice": out.append((k,60+210*a,0.88+0.10*b))
    return out
def edge(rho): return (NW*18.01528/0.602214076/rho)**(1/3)
def ice(L,rng):
    f=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]]); O=np.concatenate([f,f+.25]); bonds=[]
    for i in range(4):
        for j in range(4,8):
            d=O[j]-O[i]; d-=np.round(d)
            for s in itertools.product((-1,0,1),repeat=3):
                e=O[j]-O[i]+np.array(s)
                if abs(np.linalg.norm(e)-3**.5/4)<1e-6: bonds.append((i,j,e))
    assert len(bonds)==16
    ok=[w for w in range(1<<16) if all(sum(1 for b,(i,j,_) in enumerate(bonds) if ((w>>b)&1 and i==m) or (not (w>>b)&1 and j==m))==2 for m in range(8))]
    w=ok[rng.integers(len(ok))]; R=np.zeros((8,3,3)); n=[0]*8
    for m in range(8): R[m,0]=O[m]*L
    for b,(i,j,e) in enumerate(bonds):
        m,u=(i,e) if (w>>b)&1 else (j,-e); n[m]+=1; R[m,n[m]]=O[m]*L+0.97*u/np.linalg.norm(u)
    return R.reshape(-1,3)
inter=jnp.array((np.arange(N)//3)[:,None]!=(np.arange(N)//3)[None]); isH=np.arange(N)%3>0
RC=jnp.array(np.where(isH[:,None]&isH[None],1.70,np.where(isH[:,None]|isH[None],1.45,2.40)))
def chain(calc,kind,T,rho,rng,ps):
    L=edge(rho); P=max(1,int(np.ceil(9600/T))); t=make(NW,L,charges=True)
    def wall(R):
        d=R[:,None]-R[None]; d=d-L*jnp.round(d/L); r=jnp.sqrt((d**2).sum(-1)+jnp.eye(N)); return 0.5*jnp.where(inter&(r<RC),100*(RC-r)**2,0).sum()
    # half the wall's stiffness each way round: 100 kcal/mol/A^2 a pair
    slow=jax.jit(jax.value_and_grad(lambda R:t(R)+wall(R))); fast=jax.jit(jax.vmap(jax.grad(make(NW,L,alone=True))))
    at=Atoms(SYM,positions=np.zeros((N,3)),cell=[L]*3,pbc=True); at.calc=calc
    def Fs(c):
        g=np.array(slow(jnp.array(c))[1]); at.positions[:]=c; return -g+at.get_forces()*KC
    x=ice(L,rng) if kind=="ice" else start(2,L,rng)
    if kind=="thin": pass
    q=np.repeat(x[None],P,0); kT=KB*T*ACC*P; w=2*(kT/hbar)*np.sin(np.arange(P)*np.pi/P)
    j=np.arange(P); C=np.zeros((P,P)); C[0]=1/np.sqrt(P)
    for k in range(1,P): C[k]=np.sqrt(2/P)*(np.cos(2*np.pi*j*k/P) if k<P/2 else np.sin(2*np.pi*j*k/P))
    if P%2==0 and P>1: C[P//2]=(-1.0)**j/np.sqrt(P)
    dt,nin=0.5,3; gam=np.where(w>0,2*w,0.01); c1=np.exp(-gam*dt)[:,None,None]; c2=np.sqrt(1-c1**2)
    v=rng.normal(size=q.shape)*np.sqrt(kT/M); cs,sn=np.cos(w*dt/2)[:,None,None],np.sin(w*dt/2)[:,None,None]; W=np.where(w>0,w,1)[:,None,None]; z=(w>0)[:,None,None]
    def free(q,v):
        a,b=np.tensordot(C,q,1),np.tensordot(C,v,1)
        return a*cs+np.where(z,sn/W,dt/2)*b, b*cs-np.where(z,W*sn,0)*a
    Fsl=Fs(q.mean(0)); F=-np.array(fast(jnp.array(q))); steps=int(ps*1000/dt/nin); cap=60.0  # A/fs^2 is never near this; a guard at the start only
    for s in range(steps):
        hot=s<150
        def cl(f): return np.clip(f,-cap,cap) if hot else f
        v+=0.5*nin*dt*cl(Fsl)/M*ACC
        for _ in range(nin):
            v+=0.5*dt*cl(F)/M*ACC; a,b=free(q,v); b=c1*b+c2*np.sqrt(kT/M)*rng.normal(size=q.shape)
            q,v=np.tensordot(C.T,a,1),np.tensordot(C.T,b,1); a,b=free(q,v); q,v=np.tensordot(C.T,a,1),np.tensordot(C.T,b,1)
            F=-np.array(fast(jnp.array(q))); v+=0.5*dt*cl(F)/M*ACC
        X=q.reshape(P,NW,3,3); b=np.linalg.norm(X[:,:,1:]-X[:,:,:1],axis=-1).max()
        if not b<1.7:
            # The network knows nothing of where this one went: say so and begin again from another start.
            print("a bond of %.2f A at %.0f fs, %.0f K %.3f g/cm3: begun again; nearest "%(b,s*dt*nin,T,rho)+" ".join("%.2f"%x for x in least(q.mean(0),L)),flush=True); return None
        Fsl=Fs(q.mean(0)); v+=0.5*nin*dt*cl(Fsl)/M*ACC
    return L,P,q[rng.integers(P)]
def least(R,L):
    d=R[:,None]-R[None]; d-=L*np.round(d/L); r=np.sqrt((d**2).sum(-1)); i=np.array(inter); hh=isH[:,None]&isH[None]; oo=~isH[:,None]&~isH[None]
    X=R.reshape(-1,3,3); b=np.linalg.norm(X[:,1:]-X[:,:1],axis=2)
    return r[i&hh].min(),r[i&~hh&~oo].min(),r[i&oo].min(),b.min(),b.max()
if __name__=="__main__":
    model,out,part,of=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); ps=float(os.environ.get("PS","3")); calc=MACECalculator(model_paths=model,device="cpu",default_dtype="float32")
    import time
    for n,(k,T,rho) in enumerate(plan(None)):
        f=f"{out}/w{n:02d}.box"
        if n%of!=part or n>=int(os.environ.get("UPTO","100")) or os.path.exists(f): continue
        c0=time.time(); tries=0
        while (got:=chain(calc,k,T,rho,np.random.default_rng([41,n,tries] if tries else [41,n]),ps)) is None: tries+=1
        L,P,R=got; m=least(R,L)
        with open(f+".new","w") as h:
            h.write(f"box w{n:02d} {L/B:.10f} {N}\n")
            for i,x in enumerate(R): h.write("%d %.10f %.10f %.10f\n"%((8 if i%3==0 else 1),*(x/B)))
        os.rename(f+".new",f)
        print(f"w{n:02d} {k:6s} {T:6.0f} K {rho:.3f} g/cm3 edge {L/B:.2f} bohr beads {P}; nearest HH {m[0]:.2f} OH {m[1]:.2f} OO {m[2]:.2f}, bonds {m[3]:.2f} to {m[4]:.2f} A; {time.time()-c0:.0f} s",flush=True)
