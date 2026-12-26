"""One state of the stand-in's fluid (`../surface/truth.py`), run and stored: energy and pressure sample by sample, so that the
noise a picosecond buys and the whole course (`read_course.py`) can both be had from it. Classical nuclei.
    course.py OUT NW PS SEED T:RHO...        writes OUT/s-NW-T-RHO-SEED.npy: (energy over the lone molecules', pressure in bar) every 25 fs"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/../surface")
import truth; from truth import *
def edge(nw,rho): return (nw*18.01528/0.602214076/rho)**(1/3)
def quick(nw,L,alone=False):
    """`truth.make(nw,L)` with a sharper split of the charges' sum, so that the nearest image alone is enough near by."""
    a0=make(nw,L,alone=True)
    if alone: return a0
    n=3*nw; a=6.6/L; r=np.arange(-9,10); v=np.array(np.meshgrid(r,r,r,indexing="ij")).reshape(3,-1).T; v=v[(v[:,0]>0)|((v[:,0]==0)&((v[:,1]>0)|((v[:,1]==0)&(v[:,2]>0))))]; v=v[(v**2).sum(1)<81]
    k2=(2*np.pi/L)**2*(v**2).sum(1); w=jnp.sqrt(jnp.array(2*4*np.pi/L**3*np.exp(-k2/(4*a*a))/k2)); I=jnp.array(v); mol=np.arange(n)//3; same=jnp.array(mol[:,None]==mol[None]); eye=jnp.eye(n)
    q0=jnp.array([-2*truth.Q0,truth.Q0,truth.Q0]*nw); B=np.zeros((n,2*nw))
    for m in range(nw): B[3*m,2*m]=-1; B[3*m+1,2*m]=1; B[3*m,2*m+1]=-1; B[3*m+2,2*m+1]=1
    B=jnp.array(B); T=jnp.array(np.array(np.meshgrid(*[np.arange(-1,2)]*3)).reshape(3,-1).T*L)
    def energy(R):
        d=R[:,None]-R[None]; dm=d-L*jnp.round(d/L); r=jnp.sqrt((dm**2).sum(-1)+eye); ri=jnp.sqrt((d**2).sum(-1)+eye)
        z=jnp.exp(2j*jnp.pi/L*R[:,:,None]*jnp.arange(0,10)); z=jnp.concatenate([jnp.conj(z[:,:,:0:-1]),z],2); p=z[:,0,I[:,0]+9]*z[:,1,I[:,1]+9]*z[:,2,I[:,2]+9]*w; c,s=p.real,p.imag
        off=eye>0; A=c@c.T+s@s.T-2*a/jnp.sqrt(jnp.pi)*eye-jnp.pi/(a*a*L**3)+jnp.where(off,0.,(erfc(a*r)-erfc(ETA*r))/r)-jnp.where(same&~off,erf(ETA*ri)/ri,0.)
        A=KE*A; g=A@q0; M=B.T@(A+KQ*eye)@B; b=B.T@g; O=R[::3]; D=O[:,None]-O[None]; D=D-L*jnp.round(D/L); r2=((D[None]+T[:,None,None])**2).sum(-1)
        me=(jnp.abs(T).sum(1)==0)[:,None,None]&(jnp.eye(nw)>0)[None]; r2=jnp.where(me,1.,r2); s6=(SIG**2/r2)**3; sw=jnp.where(r2<81.,(1-r2/81.)**2,0.)
        return .5*q0@g-.5*b@jnp.linalg.solve(M,b)+a0(R)+4*EPS*jnp.where(me,0.,(s6**2-s6)*sw).sum()
    return energy
def tools(nw):
    m=jnp.array(np.tile(MASS,nw))[:,None]; w=jnp.array(MASS/MASS.sum())[None,:,None]
    def middles(R): return jnp.repeat((R.reshape(nw,3,3)*w).sum(1),3,0)
    return m,middles
def sampler(nw,L,T,dt=1.0,gamma=0.02,every=25):
    """`every` steps, then the energy and the pressure by the molecules' middles moved apart (the bonds do not enter)."""
    full=quick(nw,L); alone=make(nw,L,alone=True); g=jax.grad(full); m,mid=tools(nw); c=jnp.exp(-gamma*dt); s=jnp.sqrt((1-c*c)*KB*T*ACC/m)
    def step(st,k):
        R,V,F=st; V=V+.5*dt*F/m*ACC; R=R+.5*dt*V; V=c*V+s*jax.random.normal(k,V.shape); R=R+.5*dt*V; F=-g(R); return (R,V+.5*dt*F/m*ACC,F),None
    def look(st,k):
        st,_=jax.lax.scan(step,st,jax.random.split(k,every)); R=st[0]; return st,(jnp.stack([full(R)-alone(R),alone(R)])/nw,)
    h=1e-3; up,dn=quick(nw,L*(1+h)),quick(nw,L*(1-h))
    # Only the terms between molecules feel the box; the bonds are the same in both and drop out.
    def press(R): return (nw*KB*T-(up(R+mid(R)*h)-dn(R-mid(R)*h))/(2*h)/3)/L**3*69476.95
    def both(st,k): st,(e,)=look(st,k); return st,jnp.append(e,press(st[0]))
    run=jax.jit(lambda st,k:jax.lax.scan(both,st,jax.random.split(k,20)))
    return run,g,m
if __name__=="__main__":
    out,nw,ps,seed=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); os.makedirs(out,exist_ok=True)
    if not sys.argv[5:]:
        L=edge(nw,1.); R=jnp.array(start(int(np.ceil(nw**(1/3)-1e-9)),L,np.random.default_rng(0))[:3*nw]); a,b=make(nw,L),quick(nw,L); print("against truth.make: energy",float(a(R)),float(b(R)),"force off by at most",float(jnp.abs(jax.grad(a)(R)-jax.grad(b)(R)).max()),"of",float(jnp.abs(jax.grad(a)(R)).max()))
    for a in sys.argv[5:]:
        T,rho=map(float,a.split(":")); L=edge(nw,rho); rng=np.random.default_rng(seed); side=int(np.ceil(nw**(1/3)-1e-9)); run,g,m=sampler(nw,L,T); R=jnp.array(start(side,L,rng)[:3*nw]); key=jax.random.PRNGKey(seed)
        G=jax.jit(g)
        for i in range(300): f=-G(R); R=R+f*jnp.minimum(1e-3,0.05/jnp.abs(f).max())     # a start without overlaps
        V=jnp.sqrt(KB*T*ACC/m)*jax.random.normal(key,R.shape); st=(R,V,-g(R)); o=[]; t0=None
        for i in range(int(round((ps+4)*2))):                                          # 0.5 ps a turn, the first 4 ps thrown away
            key,k=jax.random.split(key); st,x=run(st,k); x=np.array(x)
            if i==0: t0=time.time()
            if i>=8: o.append(x)
        o=np.concatenate(o); assert np.isfinite(o).all(); np.save(f"{out}/s-{nw}-{T:.0f}-{rho:.3f}-{seed}.npy",o); np.save(f"{out}/r-{nw}-{T:.0f}-{rho:.3f}-{seed}.npy",np.array(st[0]))
        print(f"{nw} waters {T:.0f} K {rho:.3f}: energy {o[:,0].mean():.3f}, pressure {o[:,2].mean():.0f}; {(time.time()-t0)/(2*(ps+4)-1):.2f} s a half-picosecond",flush=True)
