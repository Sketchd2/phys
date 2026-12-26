"""The freezing point without an interface: the crystal's free energy from its own vibrations, then the step from those to the real
crystal, then the liquid's from `course.py`'s fluid. On the stand-in, cubic ice, classical nuclei, one order of the hydrogens.
    ice.py OUT CELLS T RHO PS SEED LAMBDA...     CELLS along an edge, 8 waters each
F = F(harmonic, exact) + integral over lambda of <U - U_harmonic>. Writes the differences and energies sample by sample."""
from course import *; import importlib.util
from ase import Atoms  # noqa: the crystal's builder wants it
def crystal(cells,rho,seed):
    src=open(os.path.dirname(os.path.abspath(__file__))+"/../surface/hundred/sample.py").read(); a=src.index("def ice"); b=src.index("inter=jnp"); d=dict(np=np,itertools=__import__("itertools")); exec(src[a:b],d); L=edge(8,rho)
    x=d["ice"](L,np.random.default_rng(seed)); g=np.arange(cells); return np.concatenate([x+L*np.array([i,j,k]) for i in g for j in g for k in g]),L*cells
if __name__=="__main__":
    out,cells,T,rho,ps,seed=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]); os.makedirs(out,exist_ok=True)
    x,L=crystal(cells,rho,7); n=len(x); nw=n//3; e=quick(nw,L); g=jax.jit(jax.grad(e)); m=np.tile(MASS,nw)
    f=f"{out}/h-{nw}-{rho:.3f}.npz"
    if not os.path.exists(f):
        from scipy.optimize import minimize
        for _ in range(3): r=minimize(lambda y:float(jax.jit(e)(jnp.array(y.reshape(-1,3)))),x.ravel(),jac=lambda y:np.array(g(jnp.array(y.reshape(-1,3)))).ravel(),method="L-BFGS-B",options=dict(maxiter=3000,maxfun=4000,ftol=1e-15,gtol=1e-7)); x=r.x.reshape(-1,3)
        h=1e-3; H=np.zeros((3*n,3*n))
        for i in range(3*n):
            y=x.ravel().copy(); y[i]+=h; a=np.array(g(jnp.array(y.reshape(-1,3)))); y[i]-=2*h; H[i]=(a-np.array(g(jnp.array(y.reshape(-1,3))))).ravel()/(2*h)
        H=(H+H.T)/2; M=np.repeat(m,3)**.5; w2=np.linalg.eigvalsh(H/M[:,None]/M[None])*ACC; print("softest and stiffest, 1/cm",np.sign(w2[:5])*abs(w2[:5])**.5*5308.8,w2[-1]**.5*5308.8); np.savez(f,x=x,H=H,w2=w2,E=r.fun)
    z=np.load(f); x0,H,E0=jnp.array(z["x"]),jnp.array(z["H"]),float(z["E"]); M=jnp.array(m)[:,None]; dt=1.0; c=jnp.exp(-.02*dt); s=jnp.sqrt((1-c*c)*KB*T*ACC/M); w=jnp.array(m/m.sum())[:,None]
    har=lambda R:E0+.5*(R-x0).ravel()@H@(R-x0).ravel()
    for lam in map(float,sys.argv[7:]):
        G=jax.grad(lambda R:lam*e(R)+(1-lam)*har(R))
        def step(S,k): 
            R,V,F=S; V=V+.5*dt*F/M*ACC; R=R+.5*dt*V; V=c*V+s*jax.random.normal(k,V.shape); V=V-(w*V).sum(0); R=R+.5*dt*V; F=-G(R); return (R,V+.5*dt*F/M*ACC,F),None
        def look(S,k): S,_=jax.lax.scan(step,S,jax.random.split(k,25)); return S,jnp.stack([e(S[0])-har(S[0]),e(S[0])-E0])/nw
        run=jax.jit(lambda S,k:jax.lax.scan(look,S,jax.random.split(k,20))); key=jax.random.PRNGKey(seed); S=(x0,s*0+jnp.sqrt(KB*T*ACC/M)*jax.random.normal(key,x0.shape),-G(x0)); o=[]
        for i in range(int(round((ps+2)*2))):
            key,k=jax.random.split(key); S,y=run(S,k)
            if i>=4: o.append(np.array(y))
        o=np.concatenate(o); np.save(f"{out}/i-{nw}-{T:.0f}-{rho:.3f}-{lam:.2f}-{seed}.npy",o); print(f"ice {nw} {T:.0f} K lambda {lam}: U-Uh {o[:,0].mean():.4f} scatter {o[:,0].std():.4f}, energy {o[:,1].mean():.4f} kcal/mol a water",flush=True)
