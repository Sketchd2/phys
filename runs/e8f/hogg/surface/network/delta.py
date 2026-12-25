import sys; sys.argv=["x","/home/user/phys/runs/e8f/hogg/surface/pilot/results"]
from pilot import *
W=arrangements(PI+"/boxes.txt"); R=results(sys.argv[1]); K=0.0433641153; o="/tmp/claude-0/s/852951123482/scratchpad/mace/"
L=[W[k][0] for k in R][0]
t=truth.make(8,L,charges=True); g1=jax.jit(jax.value_and_grad(lone))
print("edge",L,"same" if len({round(W[k][0],6) for k in R})==1 else "edges differ")
def frame(k,charges):
    X=jnp.array(W[k][1]); e,g=g1(X); E,F=R[k][0]-float(e),R[k][1]+np.array(g)
    if charges:
        tt=truth.make(8,W[k][0],charges=True); e,g=jax.value_and_grad(tt)(X); E-=float(e); F=F+np.array(g)
    a=W[k][0]; s=f'24\nLattice="{a} 0 0 0 {a} 0 0 0 {a}" Properties=species:S:1:pos:R:3:REF_forces:R:3 REF_energy={E*K:.10f} pbc="T T T" name={k}\n'
    for i,(x,f) in enumerate(zip(np.array(X),F)): s+=("O" if i%3==0 else "H")+" "+" ".join("%.9f"%v for v in x)+" "+" ".join("%.9f"%(v*K) for v in f)+"\n"
    return s,E/8,F
ks=sorted(R); tr=[k for k in ks if k[:2]=="tr"]; te=[k for k in ks if k[:2]=="te"]; tr=[tr[i] for i in np.random.default_rng(3).permutation(len(tr))]
for ch,n in((0,"lone"),(1,"charge")):
    fr={k:frame(k,ch) for k in ks}; print(n,"test: energy a water sd %.3f, force rms %.2f kcal/mol/A"%(np.std([fr[k][1] for k in te]),np.sqrt(np.mean([fr[k][2]**2 for k in te]))),"train sd %.3f force %.2f"%(np.std([fr[k][1] for k in tr]),np.sqrt(np.mean([fr[k][2]**2 for k in tr]))))
    open(o+f"tr_{n}.xyz","w").write("".join(fr[k][0] for k in tr[:28])); open(o+f"va_{n}.xyz","w").write("".join(fr[k][0] for k in tr[28:])); open(o+f"te_{n}.xyz","w").write("".join(fr[k][0] for k in te))
