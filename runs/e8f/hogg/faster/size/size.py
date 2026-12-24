"""Does what the electrons add to a cheap surface settle in a smaller box than
the liquid does? Energy a water and pressure of the stand-in's liquid and of a
cheap one (fixed charges 0.41, no response), at 8, 27, 64 molecules.
size.py truth|cheap SIDE T PS SEED"""
import sys,time,standin; from standin import *
which,side,T,ps,seed=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); nw=side**3; L=side*L0
if which=="cheap": standin.Q0=0.41
mk=lambda l:make(nw,l,fixed=which=="cheap")
e=mk(L); E=jax.jit(e); h=1e-3; up,dn=(jax.jit(mk(L*(1+s*h))) for s in(1,-1)); m=np.tile(MASS,nw)
def scaled(R,f): c=(R.reshape(nw,3,3)*MASS[:,None]).sum(1)/MASS.sum(); return R+np.repeat(c*(f-1),3,0)
def pressure(R): d=(float(up(scaled(R,1+h)))-float(dn(scaled(R,1-h))))/(2*h); return (nw*KB*T-d/3)/L**3*69476.95   # bar
R=jnp.array(np.load({2:"../surf/d8.npz",3:"../surf/d27.npz",4:"../surf/t64.npz"}[side])["R"][0]); run,g=runner(e,nw,gamma=0.02); key=jax.random.PRNGKey(seed)
key,k=jax.random.split(key); st=(R,jax.random.normal(k,R.shape)*jnp.sqrt(KB*T*ACC/jnp.array(m)[:,None]),-g(R)); u,p=[],[]; t0=time.time()
for i in range(int(ps*20)):   # 100 steps of 0.5 fs
    key,k=jax.random.split(key); st=run(st,k,KB*T); r=np.array(st[0]); u.append(float(E(st[0]))/nw); p.append(pressure(r))
    if i%200==199 or i==4: np.save(f"o-{which}-{nw}-{T:.0f}-{seed}.npy",np.array([u,p])); print(which,nw,i,round((time.time()-t0)/(i+1)*10,2),"ms a step",round(np.mean(u[len(u)//5:]),3),round(np.mean(p[len(p)//5:])),flush=True)
