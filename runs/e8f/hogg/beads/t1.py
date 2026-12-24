from rp import *
R0=np.load("../surf/d8.npz")["R"][0]
for cheap,q,n in (("charges",1,1),("charges",1,2),("charges",5,2),("charges",5,4),("lone",1,4),("lone",5,4)):
    r=Ring(8,300.,cheap,q,n=n); st=r.begin(R0,1); o=[]
    for i in range(6): st=r.run(st,jax.random.PRNGKey(i),40//n); o.append(float(r.est(st[0])[1])/8)
    print(cheap,q,n*.5,"fs: potential a water",np.round(o,2),flush=True)
