"""The lone molecule's own energy, from the 252 solves: a symmetric polynomial in Morse-like stretches and the angle, so
that it stays sensible past the solves' edges, fitted to energies and forces. Held out: every fifth.
    lone.py RESULTS"""
import sys,re,os,numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64",True); H=627.509474; B=0.529177210903
def boxes(p):
    o={};L=open(p).read().split("\n");i=0
    while i<len(L) and L[i]:
        _,k,e,n=L[i].split(); n=int(n); o[k]=(float(e)*B,np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+1+n]])*B); i+=1+n
    return o
def result(f):
    t=open(f).read(); assert "converged true" in t,f
    return float(re.search(r"energy (\S+)",t)[1])*H,-np.array([[float(x) for x in l.split()[1:]] for l in t.split("\n") if l.startswith("gradient")])*H/B
R0,A,T0=0.97,2.2,1.82
def words(top): return [(i,j,k) for i in range(top+1) for j in range(i+1) for k in range(top+1) if i+j+k<=top]
def basis(X,W):
    u,v=X[1]-X[0],X[2]-X[0]; a,b=jnp.linalg.norm(u),jnp.linalg.norm(v); t=jnp.dot(u,v)/a/b-jnp.cos(T0)
    x,y=1-jnp.exp(-A*(a-R0)),1-jnp.exp(-A*(b-R0)); return jnp.array([(x**i*y**j+x**j*y**i)*t**k/2 for i,j,k in W])
class Lone:
    def __init__(s,ids,A_,Q,top):
        s.W=words(top); s.f=jax.jit(jax.vmap(lambda X:basis(X,s.W))); s.df=jax.jit(jax.vmap(jax.jacrev(lambda X:basis(X,s.W))))
        P,G,E,F=s.rows(ids,A_,Q); wt=1/(0.02+0.01*(E-E.min())); wf=np.repeat(wt,9)*0.1; m=E.min()
        s.c=np.linalg.lstsq(np.vstack([P*wt[:,None],G*wf[:,None]]),np.concatenate([(E-m)*wt,F*wf]),rcond=1e-12)[0]; s.c[s.W.index((0,0,0))]+=m
    def rows(s,ids,A_,Q):
        X=jnp.array([A_[i][1] for i in ids]); return np.array(s.f(X)),-np.array(s.df(X)).transpose(0,2,3,1).reshape(-1,len(s.W)),np.array([Q[i][0] for i in ids]),np.concatenate([Q[i][1].reshape(-1) for i in ids])
def load(res):
    here=os.path.dirname(os.path.abspath(__file__)); A_=boxes(here+"/lone.txt"); return A_,{k:result(f"{res}/{k}.txt") for k in A_}
if __name__=="__main__":
    A_,Q=load(sys.argv[1]); ids=sorted(A_); hold=ids[::5]; m=min(q[0] for q in Q.values())
    for top in (6,7,8,9,10):
        l=Lone([i for i in ids if i not in hold],A_,Q,top); P,G,E,F=l.rows(hold,A_,Q); d=P@l.c-E; near=E-m<30; f=(G@l.c-F).reshape(len(hold),-1)
        print("degree",top,"terms",len(l.W),"held-out rms: below 30 kcal/mol %.4f, force %.3f kcal/mol/A; all (to %.0f) %.4f, %.3f"%(np.sqrt((d[near]**2).mean()),np.sqrt((f[near]**2).mean()),E.max()-m,np.sqrt((d**2).mean()),np.sqrt((f**2).mean())))
