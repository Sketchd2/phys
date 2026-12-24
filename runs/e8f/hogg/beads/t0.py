from rp import *
# harmonic check of the machinery is the free ring + one molecule: exact O-H zero point is not known, so check energy conservation of units instead
print("hbar w/kT for 3700/cm at 300 K", 2*np.pi*2.99792458e-5*3700*HBAR/(KB*300))
d=np.load("../surf/d8.npz"); R0=d["R"][0]
for cheap,q,n in (("lone",32,1),("lone",5,2),("charges",1,4)):
    r=Ring(8,300.,cheap,q,n=n); st=r.begin(R0,1); r.run(st,jax.random.PRNGKey(0),20); t=time.time(); st=r.run(st,jax.random.PRNGKey(1),20); st[0].block_until_ready(); dt=(time.time()-t)/20; print(cheap,q,n,"s per ps %.1f"%(dt*1000/(r.dt*n)),r.est(st[0]))
