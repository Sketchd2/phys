"""What the small network's runs would have said on the large networks' surface, and in the end on the electrons'.
    corrected.py STUDENT.npz LONE_RESULTS NET,NET.. EIGHT -- OUT..
OUT: the 27 waters' states (`read_states.py`). EIGHT: states of 8 waters run with BEADS=1, at temperatures and densities that span them. On each
arrangement D is the large networks' energy less the small one's, a mean over the ring's drawn beads; the free energy moves by <D> - var(D)/2kT (`../children/simulation.md`, 3), which is nothing
where the density is nothing; it is fitted as one smooth function of temperature and density and added to the runs' own, so energy, pressure and all else follow from it."""
import sys,os,glob; k=sys.argv.index("--"); NETS,EIGHT,OUTS=sys.argv[3].split(","),sys.argv[4:k],sys.argv[k+1:]; sys.argv=[sys.argv[0],sys.argv[1],sys.argv[2]]+OUTS
import io,contextlib
H=os.path.dirname(os.path.abspath(__file__)); src=open(H+"/read_states.py").read(); exec(src[:src.index("rng=np.random.default_rng(0)")])
from ring import Net; from lone import boxes; import torch; torch.set_num_threads(int(os.environ.get("THREADS","2"))); T_=[Net(n) for n in NETS]; W={}
def small(L,x):
    n=len(x); i,j,S=ST.edges(x,L); c=-(-len(i)//1500)*1500; i,j,S=ST.pad((i,j,S),c); f=W.setdefault((n,c),jax.jit(lambda x,i,j,S,L:ST.energy(p,x,i,j,S,L,jnp.array((np.arange(n)%3>0).astype(int)),n))); return float(f(jnp.array(x),jnp.array(i),jnp.array(j),jnp.array(S,float),L))
rows=[]
for d in EIGHT:
    for f in sorted(glob.glob(d+"/*.txt")):
        if os.path.basename(f) in("states.txt","holes.txt"): continue
        g={}
        for k_,(L,x) in boxes(f).items(): g.setdefault(k_.split("q")[0],[]).append(np.mean([t(x[None],L)[0][0] for t in T_])-small(L,x)); n=len(x)//3
        if len(g)<10: continue
        t,r=map(float,os.path.basename(f)[:-4].split("-")); D_=np.array([np.mean(v) for v in g.values()])/(R*t); b=np.array_split(D_,5); q=lambda d:(d.mean()-d.var(ddof=1)/2)/n
        rows.append((t,r,q(D_),np.std([q(x) for x in b],ddof=1)/5**.5)); print("  %4.0f K %.3f: D %+.3f kcal/mol a water, scatter %.2f kT a box; free energy moved %+.3f +- %.3f kcal/mol a water; %d arrangements"%(t,r,D_.mean()*R*t/n,D_.std(),rows[-1][2]*R*t,rows[-1][3]*R*t,len(D_)),flush=True)
C=np.array(rows)
class Moved:
    """The runs' free energy and what it moves by: a second smooth function with the first one's lengths, its height chosen by its own data."""
    def __init__(s,F,y): from scipy.optimize import minimize_scalar; s.F=F; s.X=np.array([(1000/t,r,3) for t,r in C[:,:2]]); s.y=y; s.e=C[:,3]+.003; s.p=F.p.copy(); s.p[2]=minimize_scalar(lambda h:Fit.nll(s,np.array([*F.p[:2],h])),bounds=(-6,6),method="bounded").x; s.al=np.linalg.solve(Fit.K(s.X,s.X,s.p)+np.diag(s.e**2),y)
    def at(s,T,rho,kind=3): T,rho=np.broadcast_arrays(np.atleast_1d(np.asarray(T,float)),np.atleast_1d(np.asarray(rho,float))); return s.F.at(T,rho,kind)+Fit.K(np.stack([1000/T,rho,np.full(T.shape,kind)],1),s.X,s.p)@s.al
    P=Fit.P; mu=Fit.mu; K=staticmethod(Fit.K)
say="boils at %.1f K (1 atm), %.1f K (10 bar); g/cm3 at 1 bar %.3f (300 K), %.3f (373 K); heat of vaporisation at 373 K %.2f kcal/mol"
print("as it was run: "+say%tell(F)); M=Moved(F,C[:,2]); print("corrected:     "+say%tell(M)); rng=np.random.default_rng(0)
J=np.array([tell(Moved(fit(rng,F.p),C[:,2]+C[:,3]*rng.normal(size=len(C)))) for _ in range(20)]); print("drawn again within the errors: +- %.1f, %.1f K; %.3f, %.3f; %.2f; came to nothing in %d of 20"%(*np.nanstd(J,0,ddof=1),np.isnan(J).any(1).sum()))
