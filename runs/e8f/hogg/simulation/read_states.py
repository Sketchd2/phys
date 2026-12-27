"""Properties out of the engine's runs (`phys-learned`): one free energy fitted to every state's energy and pressure (`states.py`), and read off it.
    read_states.py STUDENT.npz LONE_RESULTS OUT..       OUT: directories with a states.txt
The gas's second virial coefficient is asked of the same surface: two molecules at rest in shape, turned at random, moved classically."""
import sys,os; from engine import *; from truth import erf; import student as ST; from states import Fit,boil,density,R,BAR
jax.config.update("jax_enable_x64",True); z=dict(np.load(sys.argv[1])); p={k:jnp.array(v,float) for k,v in z.items() if k not in("rc","width")}; ST.RC=float(z["rc"]); W=float(z["width"])
def virial(T,n=20000,seed=2,r0=2.2,r1=16.):
    l,_=lone(sys.argv[2]); one=rest(l); rng=np.random.default_rng(seed); q=rng.normal(size=(n,2,4)); q/=np.linalg.norm(q,axis=2,keepdims=True); a,b,c,d=np.moveaxis(q,2,0)
    M=np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],-1).reshape(n,2,3,3); X=np.einsum("nmij,aj->nmai",M,one); r=r0+(r1-r0)*(np.arange(n)+rng.random(n))/n; X[:,1,:,0]+=r[:,None]; X=X.reshape(n,6,3)
    i,j=np.array([(a,b) for a in range(6) for b in range(6) if a!=b]).T; kind=jnp.array([0,1,1]*2); q=jnp.array([-2*Q0,Q0,Q0]*2)
    def e(x):     # in the open: the smooth part's Gaussians meet as erf(r/(w sqrt 2))/r, every pair and each alone
        d=jnp.linalg.norm(x[i]-x[j],axis=1); return ST.energy(p,x,i,j,jnp.zeros((30,3)),1.,kind,6)+.5*truth.KE*((q[i]*q[j]*erf(d/W/2**.5)/d).sum()+(q*q).sum()*2/(2*np.pi)**.5/W)
    u=np.array(jax.lax.map(e,jnp.array(X),batch_size=500)); f=X.copy(); f[:,3:,0]+=300; u=u-np.array(jax.lax.map(e,jnp.array(f[:200]),batch_size=200)).mean(); x=X[:,:3],X[:,3:]; h=np.arange(3)>0; d=np.linalg.norm(X[:,:3,None]-X[:,None,3:],axis=-1); near=np.where(h[:,None]&h[None],1.55,np.where(h[:,None]|h[None],1.35,2.3)); shut=(d<near).any((1,2)); u=np.where(shut,1e3,u)      # inside the walls nothing was taught: closed
    k=u.argmin(); print("deepest pair met: %.2f kcal/mol, O-O %.2f A; at 10 to 11 A the mean is %.4f"%(u[k],d[k,0,0],u[(r>10)&(r<11)].mean()))
    return np.array([(2*np.pi*r0**3/3-2*np.pi*(r1-r0)*np.mean(r*r*(np.exp(-np.clip(u/(R*t),-60,500))-1)))*.602214/18.01528 for t in T])
D=[]
for o in sys.argv[3:]:
    for s in open(o+"/states.txt"):
        if s[0]!="#" and "lost" not in s: a=[list(map(float,x.split())) for x in s.split("|")]; D.append((a[0][0],a[0][1],*a[1],*a[2]))
D=np.array(D); TT=np.arange(250.,1001.,25.); V=virial(TT); b2=lambda t:float(np.interp(1000/t,1000/TT[::-1],V[::-1])); print("second virial coefficient, cm3/mol:",*("%d K %.0f;"%(t,b2(t)*18.015) for t in (300,400,600,1000)))
GAS=[t for t in (400.,500.,700.,1000.)]
def fit(draw=None,fixed=None,leave=-1):
    x=np.delete(D,leave,0) if leave>=0 else D; g=draw.normal(size=(2,len(x))) if draw is not None else np.zeros((2,len(x))); k=BAR/(x[:,1]*R*x[:,0]); eu,ez=np.maximum(x[:,3],.02),np.maximum(x[:,5],5)*k
    return Fit([tuple(y) for y in x[:,:2]],x[:,2]+eu*g[0],x[:,4]*k-1+ez*g[1],eu,ez,[(t,b2(t),abs(b2(t))*.02+.05) for t in GAS],fixed)
def tell(F):
    h=lambda t,P:(lambda r:F.at(t,r,0)[0]*1000*R+P*BAR/r-R*t*(P*BAR/r*0+1))(density(F,t,P,lo=.4)); T=373.; return (boil(F,1.013,b2,np.arange(260.,600.,5.)),boil(F,10.,b2,np.arange(260.,600.,5.)),density(F,300.,1.,lo=.4),density(F,373.,1.,lo=.4),-(F.at(T,density(F,T,1.,lo=.4),0)[0]*1000*R)+R*T)
F=fit(); print("kernel",np.exp(F.p).round(2)); print("boils at %.1f K (1 atm), %.1f K (10 bar); g/cm3 at 1 bar %.3f (300 K), %.3f (373 K); heat of vaporisation at 373 K %.2f kcal/mol"%tell(F))
rng=np.random.default_rng(0); J=np.array([tell(fit(rng,F.p)) for _ in range(20)]); print("drawn again within the errors: +- %.1f, %.1f K; %.3f, %.3f; %.2f; came to nothing in %d of 20"%(*np.nanstd(J,0,ddof=1),np.isnan(J).any(1).sum()))
print("each state foretold by the others (energy, kcal/mol; pressure, bar), beside the run's own error:")
for i,s in enumerate(D): G=fit(fixed=F.p,leave=i); print("  %4.0f K %.2f: %+.2f (%.2f) %+6.0f (%.0f)"%(s[0],s[1],G.at(s[0],s[1],0)[0]*1000*R-s[2],s[3],G.P(np.array([s[0]]),np.array([s[1]]))[0]-s[4],s[5]))
