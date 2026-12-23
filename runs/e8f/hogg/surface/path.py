"""Consecutive 0.5 fs steps of motion: the stand-in's, from test00 at 300 K."""
from truth import *
import sys
B=0.529177210903; L=2*L0; e=make(8,L); g=jax.jit(jax.grad(e)); d=np.load("t8.npz"); i=np.where(d["T"]==300.)[0][0]; R=jnp.array(d["R"][i]); m=jnp.array(np.tile(MASS,8))[:,None]
V=jax.random.normal(jax.random.PRNGKey(4),R.shape)*jnp.sqrt(KB*300*ACC/m); F=-g(R); out=[R]
for k in range(200):   # a short run first, so that the speeds belong to the arrangement
    V=V+.25*F/m*ACC; R=R+.5*V; F=-g(R); V=V+.25*F/m*ACC
    if k>=190: out.append(R)
P=[np.array(x)/B for x in out[1:]]
z=[8,1,1]*8
def w(f,ids): 
    with open(f,"w") as o:
        for s,x in enumerate(P):
            o.write(f"box step{s} {L/B:.10f} {3*len(ids)}\n"); [o.write("%d %.10f %.10f %.10f\n"%(z[a],*x[a])) for m_ in ids for a in range(3*m_,3*m_+3)]
O=P[0][::3]; dd=O[0]-O; dd-=L/B*np.round(dd/(L/B)); n=int(np.argsort((dd**2).sum(1))[1]); w("../path2.txt",[0,n]); w("../path8.txt",range(8))
print("largest move a step, bohr",[round(float(np.abs(P[k+1]-P[k]).max()),4) for k in range(5)])
