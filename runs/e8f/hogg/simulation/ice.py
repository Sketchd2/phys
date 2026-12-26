"""The freezing point without an interface: the crystal's own vibrations give its free energy exactly in the harmonic limit, and the
step from those to the real crystal is the integral over lambda of <U - U_harmonic>. Cubic ice of 8 waters on the learned network,
one order of the hydrogens, classical nuclei: what is asked is whether the network holds a crystal and what noise the step leaves.
    ice.py MODEL LONE_RESULTS OUT T RHO PS SEED LAMBDA...
(Tried first on the stand-in of `../surface/truth.py`: its ice does not hold. At 100 K and 0.90 g/cm3 the oxygens of 64 waters are
0.45 A from where they began after 1.5 ps, and still going.)"""
from ring import *
def crystal(rho,seed):
    src=open(H_+"/../surface/hundred/sample.py").read(); d=dict(np=np,itertools=__import__("itertools")); exec(src[src.index("def ice"):src.index("inter=jnp")],d); L=edge(8,rho); return d["ice"](L,np.random.default_rng(seed)),L
H_=os.path.dirname(os.path.abspath(__file__))
if __name__=="__main__":
    out=sys.argv[3]; T,rho,ps=map(float,sys.argv[4:7]); seed=int(sys.argv[7]); os.makedirs(out,exist_ok=True); torch.set_num_threads(1); net,mol=Net(sys.argv[1]),own(sys.argv[2]); x,L=crystal(rho,7); n=len(x); nw=n//3; M=np.tile(MASS,nw)[:,None]; known=Known(nw,L); mine=jax.jit(jax.value_and_grad(lambda y:mol(y.reshape(-1,3,3)).sum()))
    def both(Y):  # (b,n,3) -> energies, gradients
        a,f=net(Y,L); e,g=known.f(jnp.array(Y)); o=[mine(jnp.array(y)) for y in Y]; return a+np.array(e)+np.array([float(v) for v,_ in o]),np.array(g)-f+np.array([np.array(h) for _,h in o])
    f=f"{out}/h-{rho:.3f}.npz"
    if not os.path.exists(f):
        from scipy.optimize import minimize
        def fun(y): e,g=both(y.reshape(1,n,3)); return e[0],g[0].ravel()
        r=minimize(fun,x.ravel(),jac=True,method="L-BFGS-B",options=dict(maxiter=600,ftol=1e-12,gtol=1e-3)); x=r.x; h=5e-3; Y=np.concatenate([x+h*np.eye(3*n),x-h*np.eye(3*n)]).reshape(-1,n,3); G=np.concatenate([both(Y[a:a+16])[1] for a in range(0,len(Y),16)]).reshape(2,3*n,3*n); K=(G[0]-G[1])/(2*h); K=(K+K.T)/2
        m=np.repeat(M,3)**.5; w2=np.linalg.eigvalsh(K/m[:,None]/m[None])*ACC; print("least and greatest, 1/cm",(np.sign(w2[:6])*abs(w2[:6])**.5*5308.8).round(1),round(w2[-1]**.5*5308.8)); np.savez(f+".tmp.npz",x=x.reshape(-1,3),K=K,w2=w2,E=r.fun); os.rename(f+".tmp.npz",f)
    z=np.load(f); x0,K,E0=z["x"],z["K"],float(z["E"]); rng=np.random.default_rng([seed,int(T)]); dt=1.; c=np.exp(-.02*dt); s=np.sqrt((1-c*c)*KB*T*ACC/M); w=M/M.sum()
    for lam in map(float,sys.argv[8:]):
        def force(R): d=(R-x0).ravel(); e,g=both(R[None]); u=E0+.5*d@K@d; return e[0]-u,e[0]-E0,-lam*g[0]-(1-lam)*(K@d).reshape(-1,3)
        R=x0.copy(); V=rng.normal(size=R.shape)*np.sqrt(KB*T*ACC/M); a,b,F=force(R); o=[]; far=0
        for i in range(int((ps+1)*1000/dt)):
            V=V+.5*dt*F/M*ACC; R=R+.5*dt*V; V=c*V+s*rng.normal(size=R.shape); V-=(w*V).sum(0); R=R+.5*dt*V; a,b,F=force(R); V=V+.5*dt*F/M*ACC
            if i>=1000 and i%10==0: o.append((a/nw,b/nw))
        o=np.array(o); q=o[:len(o)//5*5].reshape(5,-1,2).mean(1); D=(R-x0)[::3]; D-=D.mean(0); np.save(f"{out}/i-{T:.0f}-{rho:.3f}-{lam:.2f}-{seed}.npy",o); print(f"{T:.0f} K lambda {lam}: U-Uh {o[:,0].mean():+.4f} +- {q[:,0].std(ddof=1)/5**.5:.4f}, energy over the still crystal {o[:,1].mean():.4f} +- {q[:,1].std(ddof=1)/5**.5:.4f} kcal/mol a water (harmonic {.5*(3*n-3)*KB*T/nw:.4f}); oxygens at the end {np.sqrt((D**2).sum(1).mean()):.2f} A from their places",flush=True)
