"""The solved boxes and threes as training sets for the network, less what is known without it: each molecule's own energy
(`lone.py`) and the charges' long range (`../pilot.py`).
    sets.py LONE_RESULTS OUT DIR=BOXES.txt...       writes OUT/NAME.xyz, one arrangement each
Energies in eV, lengths in A. A cluster is put in a cell too wide for its images to meet within the network's reach."""
import sys,os,glob,numpy as np
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),os.path.dirname(os.path.abspath(__file__))+"/.."]
from lone import *
import truth; truth.Q0=1.7972/4.80320/(2*0.9578*np.cos(np.radians(104.5/2)))
K=0.0433641153
def open_charges(R):
    """The same smeared charges as `truth.make(charges=True)`, in the open: molecules meet, a molecule's own do not."""
    n=len(R); q=jnp.array([-2*truth.Q0,truth.Q0,truth.Q0]*(n//3)); m=np.arange(n)//3; far=jnp.array(m[:,None]!=m[None])
    d=R[:,None]-R[None]; r=jnp.sqrt(jnp.where(far,(d**2).sum(-1),1.0)); return 0.5*truth.KE*(q[:,None]*q[None]*jnp.where(far,jax.scipy.special.erf(truth.ETA*r)/r,0)).sum()
if __name__=="__main__":
    A_,Q=load(sys.argv[1]); l=Lone(sorted(A_),A_,Q,9); c=jnp.array(l.c)
    own=jax.jit(jax.value_and_grad(lambda X:(jax.vmap(lambda x:basis(x,l.W))(X.reshape(-1,3,3))@c).sum())); far=jax.jit(jax.value_and_grad(open_charges)); os.makedirs(sys.argv[2],exist_ok=True)
    for a in sys.argv[3:]:
        d,b=a.split("="); B_=boxes(b); n=0; E_=[]; F_=[]
        for k,(L,X) in B_.items():
            f=f"{d}/{k}.txt"
            if not os.path.exists(f): continue
            E,F=result(f); e,g=own(jnp.array(X)); E-=float(e); F=F+np.array(g)
            e,g=far(jnp.array(X)) if L==0 else jax.value_and_grad(truth.make(len(X)//3,L,charges=True))(jnp.array(X)); E-=float(e); F=F+np.array(g)
            L=L or 30.0; s=f'{len(X)}\nLattice="{L} 0 0 0 {L} 0 0 0 {L}" Properties=species:S:1:pos:R:3:REF_forces:R:3 REF_energy={E*K:.10f} pbc="T T T" name={k}\n'
            for i,(x,f_) in enumerate(zip(X,F)): s+=("O" if i%3==0 else "H")+" "+" ".join("%.9f"%v for v in x)+" "+" ".join("%.9f"%(v*K) for v in f_)+"\n"
            open(f"{sys.argv[2]}/{k}.xyz","w").write(s); n+=1; E_.append(E/(len(X)//3)); F_.append(F)
        if n: print(b,n,"left: energy a water %.2f +- %.2f kcal/mol, force rms %.2f kcal/mol/A"%(np.mean(E_),np.std(E_),np.sqrt(np.mean(np.concatenate(F_)**2))))
