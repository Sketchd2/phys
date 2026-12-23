from pilot import *
W=arrangements(PI+"/boxes.txt"); R=results("../pres"); L=W["train00"][0]; ks=sorted(R); tr=[k for k in ks if k[:2]=="tr"]; te=[k for k in ks if k[:2]=="te"]
pack=lambda c:(8,L,np.array([W[k][1] for k in c]),np.array([R[k][0] for k in c]),np.array([R[k][1] for k in c]))
q=np.tile([-2*truth.Q0,truth.Q0,truth.Q0],8); ew=jax.jit(truth.make(8,L,charges=True))
rows=[]
rng=np.random.default_rng(0); p=[ks[i] for i in rng.permutation(len(ks))]
for f in range(5):
    out=p[f::5]; s=LR.Surface("lr",300).fit([pack([k for k in p if k not in out])]); e=jax.jit(jax.value_and_grad(s.energy(8,L)))
    for k in out: X=W[k][1]; E,G=e(jnp.array(X)); M=q@X; rows.append((k,R[k][0]-float(E),(M**2).sum(),float(ew(jnp.array(X))),*( -np.array(G)-R[k][1]).sum(0)))
r=[x for x in rows if x[0] not in("train29",)]; d=np.array([x[1] for x in r]); M2=np.array([x[2] for x in r]); ewa=np.array([x[3] for x in r])
print("box residual sd %.2f kcal/mol; M^2 (e A)^2 %.2f +- %.2f"%(d.std(),M2.mean(),M2.std())); print("corr with M^2 %.2f, with the long-range energy %.2f"%(np.corrcoef(d,M2)[0,1],np.corrcoef(d,ewa)[0,1]))
c=np.polyfit(M2,d,1); print("slope %.2f kcal/mol per (e A)^2, against -2 pi/3V = %.2f; residual left %.2f"%(c[0],-2*np.pi*332.06/3/L**3,(d-np.polyval(c,M2)).std()))
for x in sorted(rows,key=lambda x:-abs(x[1]))[:12]: print(x[0],"%.2f M2 %.2f"%(x[1],x[2]))
