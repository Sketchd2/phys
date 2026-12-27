"""Is the electrons' energy the integral of their own forces, and where along a path does a network's miss come from?
    path.py make OUT.txt ID..             each box to where every molecule has its rest shape, its middle and turn kept, in eight even steps: IDp0 .. IDp8
    path.py read OUT.txt RESULTS NET,NET.. LONE_RESULTS"""
import sys,os,re; Z=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[Z,Z+"/..",Z+"/../../simulation"]; from engine import *; from lone import boxes,result
def at(ids):
    o={}
    for f in("first","rest","fourth","fifth","sixth","seventh","state373"): o|={k:v for k,v in boxes(f"{Z}/{f}.txt").items() if k in ids}
    return o
if sys.argv[1]=="make":
    s=np.array([[0,0,0],[.9697,0,0],[-.24277,.93872,0]]); m=np.array([15.999,1.008,1.008])[:,None]; s=s-(m*s).sum(0)/m.sum()
    with open(sys.argv[2],"w") as h:
        for k,(L,X) in at(sys.argv[3:]).items():
            Y=[]
            for x in X.reshape(-1,3,3):
                c=(m*x).sum(0)/m.sum(); u,_,v=np.linalg.svd((m*s).T@(x-c)); d=np.sign(np.linalg.det(u@v)); Y.append(s@(u*np.array([1,1,d]))@v+c)
            Y=np.concatenate(Y); print(k,"edge %.3f A; an atom moves %.3f A at most"%(L,np.linalg.norm(Y-X,axis=1).max()))
            for i in range(9):
                h.write(f"box {k}p{i} {L/B:.10f} {len(X)}\n"); [h.write("%d %.10f %.10f %.10f\n"%(8 if j%3==0 else 1,*x)) for j,x in enumerate((X+(Y-X)*i/8)/B)]
else:
    from ring import Net,EV; T=[Net(p) for p in sys.argv[4].split(",")]; l,_=lone(sys.argv[5]); own=jax.jit(jax.value_and_grad(lambda X:(jax.vmap(lambda x:basis(x,l.W))(X.reshape(-1,3,3))@jnp.array(l.c)).sum())); A=boxes(sys.argv[2])
    for k in sorted({a[:-2] for a in A if all(os.path.exists(f"{sys.argv[3]}/{a[:-1]}{i}.txt") for i in range(9))}):
        P=[A[f"{k}p{i}"] for i in range(9)]; L=P[0][0]; d=P[8][1]-P[0][1]; f=jax.jit(jax.value_and_grad(truth.make(len(d)//3,L,charges=True))); E=[];G=[];N=[]; kept=[]
        for i,(_,x) in enumerate(P):
            t=f"{sys.argv[3]}/{k}p{i}.txt"; e,F=result(t); E.append(e); G.append(-(F*d).sum()); kept.append(re.search(r"kept (\d+)",open(t).read())[1]); a,b=float(own(jnp.array(x))[0]),float(f(jnp.array(x))[0]); N.append([a+b+n(x[None],L)[0][0] for n in T])
        E=np.array(E)-E[0]; q=np.polynomial.Polynomial.fit(np.arange(9)/8,G,8).integ(); I=q(np.arange(9)/8)-q(0); n=len(d); u=1000/23.0605478/n; N=np.array(N)
        print(k,"kcal/mol; functions kept",*kept); print("  energy             ",*("%8.3f"%v for v in E)); print("  less forces' work, meV an atom",*("%7.3f"%v for v in (E-I)*u)); base=np.array([result(f"{sys.argv[3]}/{k}p{i}.txt")[0] for i in range(9)])
        for j in range(len(T)): print("  network",j,"off, meV an atom",*("%6.2f"%v for v in (N[:,j]-base)*u))
