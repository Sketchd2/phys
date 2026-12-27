"""How far apart must molecules be for a network's miss to be gone?   apart.py RESULTS HOME NET,NET.. LONE_RESULTS     (`expand.txt`; HOME: where the boxes as they were are)"""
import sys,os; Z=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[Z,Z+"/..",Z+"/../../simulation"]; from engine import *; from lone import boxes,result; from sets import open_charges; from ring import Net
def energy(f): import re; t=open(f).read(); assert "converged true" in t; return float(re.search(r"energy (\S+)",t)[1])*HA
T=[Net(p) for p in sys.argv[3].split(",")]; l,_=lone(sys.argv[4]); own=lambda X:float((jax.vmap(lambda x:basis(x,l.W))(jnp.array(X).reshape(-1,3,3))@jnp.array(l.c)).sum()); A=boxes(Z+"/offset.txt")|boxes(Z+"/expand.txt")
for k in("z05","x37","z23","z29"):
    print(k)
    for n in(k,*(f"{k}e{s}" for s in(104,110,120,135,160)),k+"open"):
        f=f"{sys.argv[1]}/{n}.txt" if n!=k else f"{sys.argv[2]}/{k}.txt"
        if not os.path.exists(f): continue
        L,X=A[n]; e=energy(f)-own(X); c=float(open_charges(jnp.array(X)) if L==0 else truth.make(8,L,charges=True)(jnp.array(X))); q=[c+t(X[None],L or 60.)[0][0] for t in T]; u=1000/23.0605478/24
        print("  %-8s %.3f g/cm3: between molecules %8.3f kcal/mol, charges alone %8.3f; networks off, meV an atom %s"%(n[3:] or "as it was",8*18.01528/.602214076/L**3 if L else 0,e,c," ".join("%+.2f"%((v-e)*u) for v in q)))
