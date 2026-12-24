"""Rings of 32 beads for a hydrogen-bonded pair of waters, cut from the
stand-in's quantum liquid at 300 K (a snapshot a picosecond), with the same
rings contracted to 5, 3 and 1; and each molecule of each alone."""
from rp import *
out=sys.argv[1]; NF=8; B=0.529177210903
r=Ring(8,float(sys.argv[2]),"lone",5); L=r.L; st=r.begin(np.load("../surf/d8.npz")["R"][10],7); key=jax.random.PRNGKey(70); full,al=None,None
two=jax.jit(jax.vmap(make(2,L))); lone=jax.jit(jax.vmap(make(2,L,alone=True))); Cs={q:np.array(contract(q)) for q in(1,3)}; D=[]
f=open(out+"/hot-rings.txt","w"); g=open(out+"/hot-alone.txt","w")
def w(h,name,X,edge): h.write(f"box {name} {edge/B if edge else 0:.10f} {len(X)}\n"+"".join("%d %.10f %.10f %.10f\n"%((8 if i%3==0 else 1),*(x/B)) for i,x in enumerate(X)))
for k in range(NF+4):
    key,s=jax.random.split(key); st=r.run(st,s,2000)
    if k<4: continue
    R=np.array(st[0]); c=R.mean(0); O=c[::3]; best=None   # the shortest O..H between molecules, by the ring's middle
    for i in range(8):
        for j in range(8):
            if i!=j:
                for h in(1,2):
                    d=c[3*j+h]-O[i]; d-=L*np.round(d/L); x=np.linalg.norm(d)
                    if best is None or x<best[0]: best=(x,i,j)
    # a different pair each time: rank by the hour of the frame
    x,i,j=best; sh=L*np.round((O[j]-O[i])/L); P2=np.concatenate([R[:,3*i:3*i+3],R[:,3*j:3*j+3]-sh],1); P2=P2-P2.mean((0,1))+L/2
    n=k-4; sets={32:P2,**{q:np.einsum("jb,bax->jax",Cs[q],P2) for q in(1,3)}}; ve={}
    for q,X in sets.items():
        ve[q]=float((two(jnp.array(X))-lone(jnp.array(X))).mean())
        for b in range(q):
            w(f,f"h{n:02d}q{q:02d}b{b:02d}",X[b],L)
            for m in(0,1): w(g,f"h{n:02d}q{q:02d}b{b:02d}m{m}",X[b][3*m:3*m+3],0)
    D.append([ve[q]-ve[32] for q in(1,3)]+[x,ve[32]]); 
D=np.array(D); print("stand-in, contracted less full, kcal/mol a pair: mean",D[:,:2].mean(0).round(3),"sd",D[:,:2].std(0,ddof=1).round(3)); print("O..H",D[:,2].round(2)); print("pair energy",D[:,3].round(1))
