"""Direct runs: the electrons on q beads every n half-femtoseconds."""
from rp import *
T,cheap,q,n,ps,seed=float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]); r=Ring(8,T,cheap,q,n=n); st=r.begin(np.load("../surf/d8.npz")["R"][seed*50+30],seed); key=jax.random.PRNGKey(seed+100); u=[]; blk=max(1,round(40/n)); t=time.time()
for i in range(int(ps*1000/(blk*n*.5))+200):
    key,k=jax.random.split(key); st=r.run(st,k,blk)
    if i>=200: u.append(float(r.est(st[0])[0]))
u=np.array(u); b=u[:len(u)//10*10].reshape(10,-1).mean(1); print(json.dumps(dict(T=T,cheap=cheap,q=q,fs=n*.5,E=u.mean(),err=b.std(ddof=1)/10**.5,s=round(time.time()-t))),flush=True)
