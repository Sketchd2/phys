"""Contracted beads against all 32, for the engine's electrons and for the
stand-in on the same rings. kcal/mol a pair: what is left after the cheap part."""
import sys,re,glob,os; from rp import *
H=627.509474; B=0.529177210903; S=".."; PI="/home/user/phys/runs/e8f/hogg/beads/real"
def en(d):
    o={}
    for f in glob.glob(d+"/r*.txt"):
        t=open(f).read(); assert "converged true" in t,f; o[os.path.basename(f)[:-4]]=float(re.search(r"energy (\S+)",t)[1])*H
    return o
L=open(PI+"/rings.txt").read().split("\n"); W={}; i=0
while i<len(L) and L[i]: _,k,e,n=L[i].split(); W[k]=np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+7]])*B; box=float(e)*B; i+=7
P_=en(S+"/pc"); P_.update(en(PI+"/results")); A=en(S+"/alone")
q0=0.3190474864323256; truth.Q0=q0; ch=jax.jit(jax.vmap(make(2,box,charges=True))); truth.Q0=0.35; st=jax.jit(jax.vmap(make(2,box))); al=jax.jit(jax.vmap(make(2,box,alone=True))); chs=jax.jit(jax.vmap(make(2,box,charges=True)))
D=[]
for r in range(16):
    k={q:[f"r{r:02d}q{q:02d}b{b:02d}" for b in range(q)] for q in(1,3,5,32)}
    if not all(x in P_ and x+"m0" in A and x+"m1" in A for v in k.values() for x in v): continue
    m={}
    for q,v in k.items():
        X=jnp.array([W[x] for x in v]); e=np.array([P_[x]-A[x+"m0"]-A[x+"m1"] for x in v]); truth.Q0=q0; c=np.array(ch(X)); truth.Q0=.35; s=np.array(st(X)-al(X)); cs=np.array(chs(X)); m[q]=[e.mean(),(e-c).mean(),s.mean(),(s-cs).mean(),e.std(),s.std()]
    d=np.array([[m[q][j]-m[32][j] for q in(1,3,5)] for j in range(4)]); D.append(d); print(f"r{r:02d} pair energy {m[32][0]:.2f} (stand-in {m[32][2]:.2f}), bead to bead sd {m[32][4]:.2f} ({m[32][5]:.2f}) | off all 32 for 1, 3, 5 beads: real",d[0].round(3),"less charges",d[1].round(3),"| stand-in",d[2].round(3),"less charges",d[3].round(3))
D=np.array(D); n=len(D)
if n>1: print(n,"snapshots: mean",*[f"\n  {t}: {D[:,j].mean(0).round(3)} +- {(D[:,j].std(0,ddof=1)/n**.5).round(3)}, sd {D[:,j].std(0,ddof=1).round(3)}" for j,t in enumerate(("real","real less charges","stand-in","stand-in less charges"))])
