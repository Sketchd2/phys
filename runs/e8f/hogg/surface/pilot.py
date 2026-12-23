"""The learning curve on the engine's own boxes. Energies kcal/mol, lengths A."""
import sys,re,glob,os,numpy as np
import truth; from truth import *
H=627.509474; B=0.529177210903; PI=os.environ.get("PILOT","/home/user/phys/runs/e8f/hogg/surface/pilot")
def arrangements(p):
    o={};L=open(p).read().split("\n");i=0
    while i<len(L) and L[i]:
        _,k,e,n=L[i].split(); n=int(n); o[k]=(float(e)*B,np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+1+n]])*B); i+=1+n
    return o
def results(d):
    o={}
    for f in glob.glob(d+"/*.txt"):
        t=open(f).read(); assert "converged true" in t,f
        o[os.path.basename(f)[:-4]]=(float(re.search(r"energy (\S+)",t)[1])*H,-np.array([[float(x) for x in l.split()[1:]] for l in t.split("\n") if l.startswith("gradient")])*H/B)
    return o
# --- the lone molecule: a symmetric polynomial in its two bonds and angle
A=arrangements(PI+"/lone.txt"); Q=results(os.environ.get("LONE",PI+"/lone")); ids=sorted(Q)
S0,T0=0.97,1.82; PW=[(i,j,k) for i in range(9) for j in range(i+1) for k in range(7) if i+j+k<=7]
def inner(X):
    u,v=X[1]-X[0],X[2]-X[0]; a,b=jnp.linalg.norm(u),jnp.linalg.norm(v); c=jnp.arccos(jnp.dot(u,v)/a/b); return (a-S0)/.1,(b-S0)/.1,(c-T0)/.3
def basis(X):
    x,y,t=inner(X); return jnp.array([(x**i*y**j+x**j*y**i)*t**k/2 for i,j,k in PW])
f0=jax.jit(jax.vmap(basis)); df=jax.jit(jax.vmap(jax.jacrev(basis)))
def design(k): X=jnp.array([A[i][1] for i in k]); E=np.array([Q[i][0] for i in k]); F=np.array([Q[i][1] for i in k]); G=np.array(df(X)).transpose(0,2,3,1).reshape(-1,len(PW)); return np.array(f0(X)),E,-G,F.reshape(-1)
def fit(k):
    P,E,G,F=design(k); M=np.vstack([P/0.02,G/0.2]); y=np.concatenate([(E-E.mean())/0.02,F/0.2]); c=np.linalg.lstsq(M,y,rcond=1e-10)[0]; c[PW.index((0,0,0))]+=E.mean(); return c
hold=ids[::5]; c=fit([i for i in ids if i not in hold]); P,E,G,F=design(hold)
print("lone molecule: %d solves, %d terms; held-out energy rms %.4f kcal/mol, force %.3f; depth %.1f"%(len(ids),len(PW),np.sqrt(((P@c-E)**2).mean()),np.sqrt(((G@c-F)**2).mean()),np.ptp(E)))
CL=jnp.array(fit(ids)); lone=lambda R:(jax.vmap(basis)(R.reshape(-1,3,3))@CL).sum()
# --- the long range: charges that give the lone molecule's own dipole (1.7972 D, this basis)
truth.Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2))); print("charge on H",truth.Q0)
truth.ETA=float(os.environ.get('ETA','1.1'))
import learn_real as LR
def make2(nw,L,fixed=False,alone=False):
    if alone: return lone
    t=truth.make(nw,L,respond=True) if os.environ.get('RESPOND') else truth.make(nw,L,charges=True); return lambda R:lone(R)+t(R)
LR.make=make2
if __name__=="__main__":
    W=arrangements(PI+"/boxes.txt"); R=results(sys.argv[1]); tr=sorted(k for k in R if k[:2]=="tr"); te=sorted(k for k in R if k[:2]=="te")
    # Mix the temperatures: every tenth goes with every other.
    tr=[tr[i] for i in np.random.default_rng(3).permutation(len(tr))]
    pack=lambda ks:(8,W[ks[0]][0],np.array([W[k][1] for k in ks]),np.array([R[k][0] for k in ks]),np.array([R[k][1] for k in ks]))
    T=pack(te); E0=np.array([float(lone(jnp.array(x))) for x in T[2]]); print("test boxes",len(te),"binding a water %.2f +- %.2f"%(((T[3]-E0)/8).mean(),((T[3]-E0)/8).std()))
    for mode in ("lr","sr"):
        for n in (8,15,len(tr)):
            if n>len(tr): continue
            s=LR.Surface(mode,int(os.environ.get("M","300"))).fit([pack(tr[:n])]); m,sd,f,F=LR.test(s,T)
            print(mode,"boxes",n,"energy off %+.3f +- %.3f kcal/mol/water, force %.2f of %.1f"%(m,sd,f,F),flush=True)
