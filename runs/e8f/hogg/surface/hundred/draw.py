"""Where the next boxes' nuclei are, drawn from the surface as it stands (`../../cheaper.md`): at the temperatures and
pressures the goal names, the box finding its own density, with quantum nuclei. What cannot exist is not drawn, and there
is no list of least distances: an arrangement is there because the surface, at that temperature, goes there.

    draw.py NET,NET.. LONE_RESULTS OUTDIR PART OF

Energy: the lone molecule's own (`lone.py`) on every bead; on the beads' mean, the charges and the mean of the networks. A
chain in which a bond passes 1.55 A (60 kcal/mol of strain) was pulled apart where the networks know nothing: said, and begun again.
Each snapshot is one bead at random, written with its energy between molecules, how far the networks disagree about its forces and energy,
and where its energy stands among its own chain's (z)."""
import sys,os,time,numpy as np
D=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[D,D+"/.."]
import lone as LN; from lone import jax,jnp
import truth; from truth import KE,ETA,MASS,KB,ACC,erfc,erf,start
import sample as OLD
import torch; torch.set_num_threads(1)
from mace.calculators import MACECalculator; from ase import Atoms
truth.Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2))); NW,N,KC,B=8,24,23.0605478,0.529177210903; BAR=1.4393e-5; HB=OLD.hbar
M=np.tile(MASS,NW)[:,None]; K1=truth.kvec(1.0,4.5); k2=(K1**2).sum(1); PF=8*jnp.pi/k2*jnp.exp(-k2/81.0); q0=jnp.array([-2*truth.Q0,truth.Q0,truth.Q0]*NW)
mol=np.arange(N)//3; same=jnp.array(mol[:,None]==mol[None]); eye=jnp.eye(N); TT=jnp.array(np.array(np.meshgrid(*[np.arange(-1,2)]*3)).reshape(3,-1).T*1.0); org=(jnp.abs(TT).sum(1)==0)[:,None,None]
def charges(R,L):
    """`truth.make(charges=True)` for a box whose edge may change."""
    a=4.5/L; ph=R@(K1.T/L); c,s=jnp.cos(ph),jnp.sin(ph); Sc,Ss=q0@c,q0@s; d=R[:,None]-R[None]; dm=d-L*jnp.round(d/L)
    rr=jnp.sqrt(((dm[None]+L*TT[:,None,None])**2).sum(-1)+jnp.where(eye>0,1e-8,0)[None]); drop=org&(eye>0)[None]; rs=jnp.where(drop,1.0,rr)
    A=jnp.where(drop,0.0,(erfc(a*rs)-erfc(ETA*rs))/rs).sum(0)-2*a/jnp.sqrt(jnp.pi)*eye; ri=jnp.sqrt((d**2).sum(-1)+eye); A=A-jnp.where(same&(eye==0),erf(ETA*ri)/ri,0.0)
    return 0.5*KE*(q0@A@q0+(PF/L*(Sc**2+Ss**2)).sum())
class Surface:
    def __init__(s,nets,res):
        A_,Q=LN.load(res); l=LN.Lone(sorted(A_),A_,Q,9); c=jnp.array(l.c); own=lambda X:LN.basis(X,l.W)@c
        s.m=min(q[0] for q in Q.values()); s.own=jax.jit(jax.vmap(jax.vmap(jax.grad(own)))); s.e=jax.jit(jax.vmap(own)); s.far=jax.jit(jax.value_and_grad(charges))
        s.C=[MACECalculator(model_paths=n,device="cpu",default_dtype="float32") for n in nets]; s.at=Atoms(["O","H","H"]*NW,positions=np.zeros((N,3)),cell=[9]*3,pbc=True)
    def nets(s,R,L):
        E,F=[],[]; s.at.set_cell([L]*3); s.at.positions[:]=R
        for c in s.C: c.calculate(s.at,["energy","forces"]); E.append(c.results["energy"]*KC); F.append(c.results["forces"]*KC)
        return np.array(E),np.array(F)
    def between(s,R,L):
        e,g=s.far(jnp.array(R),L); E,F=s.nets(R,L); return float(e)+E.mean(),F.mean(0)-np.array(g),E,F
# ROUND: another round's conditions lie between the last one's, and its chains start elsewhere.
ROUND=int(os.environ.get("ROUND","0"))
def grid(n,g): return (0.5+0.381966*ROUND+np.arange(n)/g)%1
def plan(nl,nt,ni):
    g=(1+5**.5)/2; o=[]
    for a,b in zip(grid(nl,g),grid(nl,2**-.5)): o.append(("liquid",240*(620/240)**a,1000**b))
    for a,b in zip(grid(nt,g),grid(nt,2**-.5)): o.append(("thin",300*(1000/300)**a,0.05*12**b))
    for a,b in zip(grid(ni,g),grid(ni,2**-.5)): o.append(("ice",100+170*a,1000**b))
    return o
def chain(S,kind,T,x,rng,ps,every):
    L=OLD.edge(x if kind=="thin" else 0.92 if kind=="ice" else 0.95); P=max(1,int(np.ceil(9600/T))); R=OLD.ice(L,rng) if kind=="ice" else start(2,L,rng); q=np.repeat(R[None],P,0); kt=KB*T; kT=kt*ACC*P
    j=np.arange(P); w=2*(kT/HB)*np.sin(j*np.pi/P); C=np.zeros((P,P)); C[0]=P**-.5
    for k in range(1,P): C[k]=np.sqrt(2/P)*(np.cos(2*np.pi*j*k/P) if k<P/2 else np.sin(2*np.pi*j*k/P))
    if P%2==0: C[P//2]=(-1.0)**j/np.sqrt(P)
    dt,nin=0.5,3; c1=np.exp(-np.where(w>0,2*w,0.01)*dt)[:,None,None]; c2=np.sqrt(1-c1**2); v=rng.normal(size=q.shape)*np.sqrt(kT/M); cs,sn=np.cos(w*dt/2)[:,None,None],np.sin(w*dt/2)[:,None,None]; W=np.where(w>0,w,1)[:,None,None]; z=(w>0)[:,None,None]
    def free(q,v): a,b=np.tensordot(C,q,1),np.tensordot(C,v,1); return a*cs+np.where(z,sn/W,dt/2)*b,b*cs-np.where(z,W*sn,0)*a
    fast=lambda q:-np.array(S.own(jnp.array(q).reshape(P,NW,3,3))).reshape(P,N,3)
    U,Fs,_,_=S.between(q.mean(0),L); F=fast(q); out=[]; seen=[]; dl=0.02; ok=n=0
    for s in range(int(ps*1000/dt/nin)):
        cl=(lambda f:np.clip(f,-80,80)) if s<150 else (lambda f:f)
        v+=0.5*nin*dt*cl(Fs)/M*ACC
        for _ in range(nin):
            v+=0.5*dt*cl(F)/M*ACC; a,b=free(q,v); b=c1*b+c2*np.sqrt(kT/M)*rng.normal(size=q.shape); a,b=free(np.tensordot(C.T,a,1),np.tensordot(C.T,b,1)); q,v=np.tensordot(C.T,a,1),np.tensordot(C.T,b,1); F=fast(q); v+=0.5*dt*cl(F)/M*ACC
        X=q.reshape(P,NW,3,3); b=np.linalg.norm(X[:,:,1:]-X[:,:,:1],axis=-1)
        if not (b.max()<1.55 and b.min()>0.55): print(f"  {kind} {T:.0f} K {x:.3g}: a bond of {b.min():.2f} or {b.max():.2f} A at {s*dt*nin:.0f} fs, begun again",flush=True); return None
        U,Fs,_,_=S.between(q.mean(0),L); v+=0.5*nin*dt*cl(Fs)/M*ACC
        if kind!="thin" and s>150 and s%8==0:
            n+=1; L2=L*np.exp(rng.uniform(-dl,dl)); com=q.mean(0).reshape(NW,3,3).mean(1); sh=np.repeat(com*(L2/L-1),3,0); U2,F2,_,_=S.between(q.mean(0)+sh,L2)
            if L2<12 and np.log(rng.random())<-(U2-U+x*BAR*(L2**3-L**3))/kt+(NW+1)*3*np.log(L2/L): q=q+sh; L,U,Fs=L2,U2,F2; ok+=1
        if s*dt*nin>=ps*400 and s%40==0:
            r=q[rng.integers(P)]; e,_,Es,Fn=S.between(r,L); seen.append(e/NW)
            if s*dt*nin>=ps*600 and s%every==0: out.append((L,r,e/NW,np.sqrt(((Fn-Fn.mean(0))**2).mean())*43.364,Es.std(ddof=1)/N*43.364 if len(Es)>1 else 0,len(seen)-1))
    seen=np.array(seen); return [(L,r,e,f,u,(e-np.delete(seen,i).mean())/np.delete(seen,i).std(ddof=1)) for L,r,e,f,u,i in out],ok/max(n,1)
if __name__=="__main__":
    S=Surface(sys.argv[1].split(","),sys.argv[2]); out,part,of=sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); nl,nt,ni=map(int,os.environ.get("PLAN","44,24,12").split(",")); ps=float(os.environ.get("PS","2"))
    pl=plan(nl,nt,ni); order=np.random.default_rng(8).permutation(len(pl))
    for i,m in enumerate(order):
        if i%of!=part or i>=int(os.environ.get("UPTO","999")) or os.path.exists(f"{out}/c{m:02d}.npz"): continue
        k,T,x=pl[m]; t=time.time(); tries=0
        while tries<6 and (g:=chain(S,k,T,x,np.random.default_rng([97,m,tries]+[ROUND]*(ROUND>0)),ps,400)) is None: tries+=1
        if g is None: print(f"c{m:02d} {k} {T:.0f} K {x:.3g}: given up",flush=True); continue
        sn,acc=g; np.savez(f"{out}/c{m:02d}.npz",kind=k,T=T,x=x,L=[s[0] for s in sn],R=[s[1] for s in sn],e=[s[2] for s in sn],f=[s[3] for s in sn],u=[s[4] for s in sn],z=[s[5] for s in sn],again=tries)
        print(f"c{m:02d} {k:6s} {T:4.0f} K {x:7.3g} {'g/cm3' if k=='thin' else 'bar  '} density "+" ".join("%.3f"%(NW*18.01528/0.602214076/s[0]**3) for s in sn)+"; between "+" ".join("%.1f"%s[2] for s in sn)+"; disagree "+" ".join("%.0f"%s[3] for s in sn)+" meV/A, "+" ".join("%.1f"%s[4] for s in sn)+f" meV/atom; z "+" ".join("%+.1f"%s[5] for s in sn)+f"; again {tries}, box moves {acc:.2f}, {time.time()-t:.0f} s",flush=True)
