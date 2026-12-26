"""How many temperatures and densities does the goal need? (`../children/simulation.md`, 2)

One function holds every property: the free energy over the ideal gas's, a = beta F_ex / N, of beta and density. A run at one
state gives two of its slopes: the energy, d a / d beta, and the pressure, rho d a / d rho = beta P / rho - 1. It is
nothing where the density is nothing. So a is learned as a smooth function (a Gaussian process) from the runs' slopes,
and everything is read off it, the boiling line too. No path of integration is chosen: any set of runs that joins the thin gas to
the liquid by way of the hot fluid will do.

Asked of a substance whose every answer is known: the published equation of water (IAPWS-95, the `iapws` package). It is a TEST
OBJECT. It stands for "some substance with a boiling line", and none of its numbers go into the engine.

    states.py            the table of designs"""
import sys,numpy as np
from iapws.iapws95 import IAPWS95
W=IAPWS95(); R=0.0019872041; M=18.015268; Tc,rc=647.096,0.322; BAR=1/41.84*M/1000   # bar cm3/g -> kcal/mol
def exact(T,rho):
    """a, the energy over the ideal gas's (kcal/mol a molecule), beta P/rho - 1, from the residual Helmholtz energy."""
    f=W._phir(Tc/T,rho/rc); return f["fir"],R*Tc*f["firt"],rho/rc*f["fird"]
class Fit:
    """a = rho * g(x, rho), g a Gaussian process with a squared-exponential kernel in x = 1000/T and rho (g/cm3). What the kernel's
    two lengths and height are is chosen by the data's own likelihood, not by hand."""
    def __init__(s,S,u,z,eu,ez,B=(),fixed=None):
        # rows: (T, rho, kind) with kind 0 = d a/d x (= u*(1/R)/1000), 1 = rho d a / d rho
        s.X=np.array([(1000/T,r,0) for T,r in S]+[(1000/T,r,1) for T,r in S]+[(1000/T,0.,2) for T,_,_ in B]); c=1/(1000*R)
        s.y=np.concatenate([np.array(u)*c,z,[b for _,b,_ in B]]); s.e=np.concatenate([np.array(eu)*c,ez,[e for *_,e in B]])
        from scipy.optimize import minimize
        # Two smooth parts: one bends easily and is small, the other is stiff and large.
        s.p=fixed if fixed is not None else min((minimize(s.nll,p0,method="L-BFGS-B",bounds=[(-1,3),(-2,2),(0,8)]) for p0 in ([.5,-.3,3.],[1.,.3,5.])),key=lambda m:m.fun).x
        K=s.K(s.X,s.X,s.p)+np.diag(s.e**2+1e-10); s.L=np.linalg.cholesky(K); s.al=np.linalg.solve(s.L.T,np.linalg.solve(s.L,s.y))
    @staticmethod
    def K(A,B,p):
        lx,lr,h=np.exp(p); xa,ra,ka=(A[:,i][:,None] for i in range(3)); xb,rb,kb=(B[:,i][None] for i in range(3)); dx,dr=(xa-xb)/lx,(ra-rb)/lr
        k=h**2*np.exp(-.5*(dx**2+dr**2))
        # the parts of rho g(x,rho): kind 0 d/dx, 1 rho d/drho, 2 g itself (at rho -> 0: the second virial coefficient), 3 a
        def side(kind,r,sg,d):  # polynomial factors as (constant, times d/drho)
            return np.where(kind==1,r,np.where(kind==2,1.,r)),np.where(kind==1,r*r,0.)
        a0,a1=side(ka,ra,1,dr); b0,b1=side(kb,rb,-1,dr); da,db=-dr/lr,dr/lr; dd=(1-dr**2)/lr**2
        q=a0*b0+a1*b0*da+a0*b1*db+a1*b1*dd
        g=np.where((ka==0)&(kb==0),(1-dx**2)/lx**2,np.where(ka==0,-dx/lx,np.where(kb==0,dx/lx,1.))); return k*q*g
    def nll(s,p):
        try: L=np.linalg.cholesky(s.K(s.X,s.X,p)+np.diag(s.e**2+1e-10))
        except np.linalg.LinAlgError: return 1e10
        w=np.linalg.solve(L,s.y); return .5*w@w+np.log(np.diag(L)).sum()
    def at(s,T,rho,kind=3): 
        T,rho=np.broadcast_arrays(np.atleast_1d(np.asarray(T,float)),np.atleast_1d(np.asarray(rho,float))); return s.K(np.stack([1000/T,rho,np.full(T.shape,kind)],1),s.X,s.p)@s.al
    def P(s,T,rho): return (1+s.at(T,rho,1))*rho*R*T/BAR                                  # bar
    def mu(s,T,rho): return R*T*(np.log(rho)+s.at(T,rho)+s.at(T,rho,1))                      # less what depends on T alone
class Truth:
    def at(s,T,rho,kind=3):
        T,rho=np.broadcast_arrays(np.atleast_1d(np.asarray(T,float)),np.atleast_1d(np.asarray(rho,float))); o=np.array([exact(t,r) for t,r in zip(T,rho)]); return o[:,{3:0,1:2,0:1}[kind]]/(1000*R if kind==0 else 1)
    P=Fit.P; mu=Fit.mu
def density(F,T,P,lo=0.55,hi=1.25):
    r=np.linspace(lo,hi,141); p=F.P(np.full(141,T),r)-P; i=np.where((p[:-1]<0)&(p[1:]>=0))[0]
    if not len(i): return np.nan
    i=i[-1]; return r[i]-p[i]*(r[i+1]-r[i])/(p[i+1]-p[i])
def boil(F,P,b2,T=np.arange(280.,560.,5.)):
    """Where the liquid at P and the gas (ideal and its second virial coefficient) have one chemical potential."""
    d=[]
    for t in T:
        r=density(F,t,P); b=b2(t); g=P*BAR/(R*t); g=(np.sqrt(1+4*b*g)-1)/(2*b) if 1+4*b*g>0 else np.nan; d.append(F.mu(t,np.array([r]))[0]-R*t*(np.log(g)+2*b*g) if r==r else np.nan)
    d=np.array(d); i=np.where((d[:-1]<0)&(d[1:]>=0))[0]; return np.nan if not len(i) else T[i[0]]-d[i[0]]*(T[1]-T[0])/(d[i[0]+1]-d[i[0]])
b2=lambda T:exact(T,1e-4)[2]/1e-4     # cm3/g
def noise(T,ps,N=27,rho=1.0):
    """Errors of a run of `ps` picoseconds in energy (kcal/mol a water) and pressure (bar): measured on the stand-in (`noise.py`)."""
    import json,os; f=os.path.join(os.path.dirname(os.path.abspath(__file__)),"noise.json"); s=(27/N/ps)**.5
    if not os.path.exists(f): return .11*s,790*s
    d=json.load(open(f)); X=np.array([1000/T,rho]); g=lambda c:float(np.exp(np.dot(c,[1,X[0],X[1],X[1]**2]))); return g(d["u"])*s,g(d["p"])*s
def run(S,ps,seed,virial=True,out=False,N=27):
    rng=np.random.default_rng(seed); u,z,eu,ez=[],[],[],[]; ps=np.broadcast_to(ps,len(S))
    for (T,r),q in zip(S,ps):
        _,U,Z=exact(T,r); a,b=noise(T,q,N,r); b*=BAR/(r*R*T); eu.append(a);ez.append(b);u.append(U+a*rng.normal());z.append(Z+b*rng.normal())
    B=[(t,b2(t)*(1+.03*rng.normal()),abs(b2(t))*.03+.05) for t in (400.,500.,700.,1000.)] if virial else []
    return Fit(S,u,z,eu,ez,B)
C=[(T,P) for T in (275,300,350,400,450,500) for P in (30,200,500,1000)]
HOT=[(700,.1),(700,.3),(800,.5),(1000,.2),(1000,.6)]
def told(F):
    """Boiling point at 1 atm and 10 bar; densities; heat capacities (the excess's, cal/mol/K); pressures of the hot fluid."""
    h=lambda t,P:(lambda r:F.at(t,r,0)[0]*1000*R+P*BAR/r)(density(F,t,P))
    return [boil(F,1.013,b2)],[boil(F,10.,b2)],[density(F,T,P) for T,P in C],[(h(T+10,P)-h(T-10,P))/20*1000 for T,P in C],[F.P(np.array([T]),np.array([r]))[0] for T,r in HOT]
def judge(F):
    global TRUE
    if "TRUE" not in globals(): TRUE=told(Truth())
    r_=lambda x:np.sqrt(np.mean(np.square(x))); q=[np.array(a)/(np.array(b) if k in(2,4) else 1)-(1 if k in(2,4) else np.array(b)) for k,(a,b) in enumerate(zip(told(F),TRUE))]
    return q[0][0],q[1][0],100*r_(q[2]),r_(q[3]),100*r_(q[4])
def designs():
    hot=[(1000,x) for x in (.1,.25,.45,.65,.85,1.05)]; mid=[(720,x) for x in (.12,.35,.65)]; q=lambda T,*r:[(T,x) for x in r]
    return {
     "10: hot 6, liquid 2 x 2":hot+q(260,.98,1.06)+q(500,.8,1.0),
     "13: and one more temperature, one at 720 K":hot+q(260,.98,1.06)+q(370,.93,1.05)+q(520,.8,1.0)+q(720,.4),
     "15: hot 6, liquid 3 x 3":hot+q(260,.98,1.04,1.10)+q(370,.92,1.,1.08)+q(550,.75,.88,1.0),
     "18: and three at 720 K":hot+q(260,.98,1.04,1.10)+q(370,.92,1.,1.08)+q(550,.75,.88,1.0)+mid,
     "21: and another liquid temperature":hot+q(260,.98,1.04,1.10)+q(330,.96,1.02,1.08)+q(420,.88,.97,1.06)+q(550,.75,.88,1.0)+mid}
if __name__=="__main__":
    t=Truth(); print("the test object boils at %.1f K at 1 atm, %.1f at 10 bar"%(boil(t,1.013,b2),boil(t,10.,b2)))
    for n,S in list(designs().items())[slice(*map(int,sys.argv[1:3])) if sys.argv[1:] else slice(None)]:
        for ps in (1e6,100,30):
            J=np.array([judge(run(S,ps,s)) for s in range(1 if ps==1e6 else 8)]); q=np.sqrt(np.nanmean(J**2,0)); print("%-44s %8s ps: boiling %.1f K at 1 atm, %.1f at 10 bar; density %.2f%%, heat capacity %.1f cal/mol/K, hot gas's pressure %.1f%%"%(n,"no noise" if ps==1e6 else ps,*q),"lost" if np.isnan(J).any() else "",flush=True)
