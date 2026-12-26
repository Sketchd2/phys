"""The whole course on the stand-in: 21 states of 27 waters, one free energy fitted to them all, and the boiling line read off it.
The error is what comes back from data drawn again within each run's own error; the check on it is two halves of every run, fitted apart.
    read_course.py OUT"""
import sys,os,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from states import *; import states; from noise import error
from course import make,start,edge,MASS,KB,jnp,jax,truth
def virial(T,n=40000,seed=2):
    """B2 (cm3/g) of the stand-in: two molecules of the lone shape, turned at random, r from 2.2 A out (inside it a wall)."""
    rng=np.random.default_rng(seed); one=np.array([[0,0,0],[.7572,.5865,0],[-.7572,.5865,0]])*truth.ROH/.9578; q=rng.normal(size=(n,2,4)); q/=np.linalg.norm(q,axis=2,keepdims=True); a,b,c,d=np.moveaxis(q,2,0)
    M=np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],-1).reshape(n,2,3,3); X=np.einsum("nmij,aj->nmai",M,one); r=2.2+(20-2.2)*(np.arange(n)+rng.random(n))/n; X[:,1,:,0]+=r[:,None]
    e=make(2,80.); u=np.array(jax.lax.map(e,jnp.array(X.reshape(n,6,3)),batch_size=500)); far=X.copy(); far[:,1,:,0]+=20; u0=2*float(make(2,80.,alone=True)(jnp.array(np.concatenate([one,one+30]))))/2; u=u-u0
    f=lambda t:(2*np.pi*2.2**3/3-2*np.pi*17.8*np.mean(r*r*(np.exp(-np.minimum(np.maximum(u,-40)/(KB*t),500))-1)))*.602214/18.01528
    return np.array([f(t) for t in T])
D={}
for f in sorted(glob.glob(sys.argv[1]+"/s-27-*.npy")): _,_,T,r,_=os.path.basename(f)[:-4].split("-"); D[float(T),float(r)]=np.load(f)
S=list(D); TT=np.arange(250.,1001.,25.); V=virial(TT); b2=lambda t:float(np.interp(1000/t,1000/TT[::-1],V[::-1])); print("second virial coefficient, cm3/mol:",*("%d K %.0f;"%(t,b2(t)*18.015) for t in (300,400,600,1000)))
def fit(part=slice(None),draw=None,fixed=None,leave=()):
    u,z,eu,ez=[],[],[],[]; K=[s for s in S if s not in leave]
    for T,r in K:
        x=D[T,r]; n=len(x); x=x[part(n)] if callable(part) else x; ps=len(x)*.025; a,b=error(D[T,r][:,0])[0]/ps**.5,error(D[T,r][:,2])[0]/ps**.5; g=draw.normal(size=2) if draw is not None else (0,0); k=BAR/(r*R*T); u.append(x[:,0].mean()+a*g[0]); z.append(x[:,2].mean()*k-1+b*k*g[1]); eu.append(a); ez.append(b*k)
    return Fit(K,u,z,eu,ez,[(t,b2(t),abs(b2(t))*.02+.05) for t in (400.,500.,700.,1000.)],fixed)
F=fit(); tell=lambda F:(boil(F,1.013,b2,np.arange(255.,560.,5.)),boil(F,10.,b2,np.arange(255.,560.,5.)),density(F,300.,1.,lo=.4))
print("kernel",np.exp(F.p).round(2)); print("boils at %.1f K (1 atm), %.1f K (10 bar); density at 300 K and 1 bar %.3f"%tell(F))
rng=np.random.default_rng(0); J=np.array([tell(fit(draw=rng,fixed=F.p)) for _ in range(12)]); print("drawn again within the errors: +- %.1f, %.1f K, %.4f"%tuple(J.std(0,ddof=1)))
for n,h in (("first halves",lambda n:slice(0,n//2)),("second halves",lambda n:slice(n//2,n))): print(n,"%.1f %.1f %.3f"%tell(fit(h,fixed=F.p)))
print("each state foretold by the others (energy off, kcal/mol; pressure off, bar):"); 
for s in S: G=fit(leave=(s,),fixed=F.p); T,r=s; print("  %4.0f K %.2f: %+.3f %+6.0f"%(T,r,G.at(T,r,0)[0]*1000*R-D[s][:,0].mean(),G.P(np.array([T]),np.array([r]))[0]-D[s][:,2].mean()))
