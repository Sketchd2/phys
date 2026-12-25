"""Second virial coefficients of water, carbon dioxide and the two together with
each exchange partner. b2.py PARTNER-DIR [PBE-DIR] (PBE-DIR: surface_box results
for the pairs, energies without a non-local part, which PBE alone has more of).

The pairs were drawn at random, so their mean carries the draw's noise. It is
taken down by a control: a pair law (charges, exponentials, damped r^-6 between
atoms) fitted to the same energies has the same noise, and its own coefficient
is known from millions of draws: B2 = B2(law) + mean(solved - law). The law need
not be right; what it misses stays in the second term, and the error given is the
scatter of that. A partner's law is PBE's, which 300 pairs fix, and a law of the
difference with two numbers a kind of atom pair: fitted by itself to a few tens
of pairs a law finds wells where there are none. Rigid molecules, classical nuclei, cm3/mol."""
import sys,re,json,os,numpy as np
from scipy.optimize import least_squares
D=os.path.dirname(os.path.abspath(__file__)); O=D+"/../overnight/"; J=json.load(open(O+"pairs.json")); R0,R1=J["R0"],J["R1"]; KB=0.0019872041; CM3=0.602214; B=0.529177210903; H=627.5095
T=[300,400,600,800,1200]; REF={"ww":[-1201,-349,-100,-44,-10],"cc":[-121,-60,-13,6,23],"wc":[-187,-85,-24,-3,12]}
NAMES=["pbe","pbe-df1","df1","cx","df2","rev-df2"]; FINE="20,10s"
X={}; L=open(O+"pairs.txt").read().split("\n"); i=0
while i<len(L) and L[i]: _,k,_,n=L[i].split(); X[k]=np.array([[float(x) for x in l.split()] for l in L[i+1:i+1+int(n)]]); i+=1+int(n)
def solved(k):
    f=f"{sys.argv[1]}/{k}.txt"
    if not os.path.exists(f): return None
    t=open(f).read(); e={}
    if "converged true" not in t: return None
    for a,g,v in re.findall(r"^whole (\S+) (\S+) (-\S+)$",t,re.M): e[a if g in("-",FINE) else a+" "+g]=float(v)*H
    return e
# The molecule alone, over forty of the orientations it has in the pairs: the grids'
# directions are fixed, and one lying along an axis is 0.006 (PBE) to 0.017 kcal/mol
# from the rest, which over all the pairs' volume was 50 cm3/mol at 300 K.
def turned(k):
    e=[]
    for j in range(40):
        t=open(f"{D}/turned/{k}{j}.txt").read(); e.append({a if g in("-",FINE) else a+" "+g:float(v)*H for a,g,v in re.findall(r"^whole (\S+) (\S+) (-\S+)$",t,re.M)})
    return {n:np.mean([x[n] for x in e]) for n in e[0]}
one={k:turned(k) for k in "wc"}
# What two molecules 30 A apart have less each in the same place, the same for every
# partner to 0.0001: the solver's own zero, and not the pair's.
ZERO={"cc":-0.0052,"wc":-0.0029,"ww":-0.0038}
def pbe(k):
    f=f"{sys.argv[2]}/{k}.txt" if len(sys.argv)>2 else ""
    if not os.path.exists(f): return None
    t=open(f).read(); return float(re.search(r"^energy (\S+)",t,re.M)[1])*H if "converged true" in t else None
def law(kind):
    """The law's shape: how many parameters, and u(p, a, b) for atoms a, b (.., n, 3)."""
    za,zb=({"w":[0,1,1],"c":[2,0,0]}[x] for x in kind); types=sorted({(min(x,y),max(x,y)) if kind[0]==kind[1] else (x,y) for x in za for y in zb}); at={t:i for i,t in enumerate(types)}; ix=[[at[(min(x,y),max(x,y)) if kind[0]==kind[1] else (x,y)] for y in zb] for x in za]; m=len(types)
    def u(p,a,b):
        r=np.sqrt(((a[...,:,None,:]-b[...,None,:,:])**2).sum(-1)); q=np.array(ix); A,s,C=np.exp(p[:m])[q],p[m:2*m][q],p[2*m:3*m][q]
        qa,qb=[np.array({"w":[-2,1,1],"c":[2,-1,-1]}[x]) for x in kind]; qq=p[-1]*np.outer(qa,qb)
        return (A*np.exp(-s*(r-3))-C*1e3/(r**6+3.0**6*(2.2/3)**6)+qq*332.06/r).sum((-1,-2))
    return 3*m+1,u,m
def fit(kind,a,b,y):
    n,u,m=law(kind); w=1/(0.05+np.abs(np.clip(y,0,None))/3+0.02*np.abs(y)); ok=y<60; best=None
    for q in(0.05,0.15,-0.05 if kind=="wc" else 0.1):
        p0=np.r_[np.full(m,-1.0),np.full(m,3.0),np.full(m,0.3),q]
        s=least_squares(lambda p: np.r_[(np.clip(u(p,a,b),-50,200)-y)[ok]*w[ok],1e-2*(p-p0)],p0,max_nfev=300)
        if best is None or s.cost<best.cost: best=s
    return best.x,u
def shift(kind,a,b,y):
    """The difference two energies of one pair make: r^-6, damped, and an exponential
    of one range, for each kind of atom pair."""
    n,_,m=law(kind); za,zb=({"w":[0,1,1],"c":[2,0,0]}[x] for x in kind); same=kind[0]==kind[1]; types=sorted({(min(x,y),max(x,y)) if same else (x,y) for x in za for y in zb}); ix=np.array([[types.index((min(x,y),max(x,y)) if same else (x,y)) for y in zb] for x in za])
    def terms(a,b):
        r=np.sqrt(((a[...,:,None,:]-b[...,None,:,:])**2).sum(-1)); f=np.stack([-1e3/(r**6+400.),np.exp(-1.8*(r-3))]); return np.stack([(f[k]*(ix==t)).sum((-1,-2)) for k in(0,1) for t in range(m)],-1)
    A=terms(a,b); w=1/(0.03+0.05*np.abs(y)); p=np.linalg.lstsq(np.r_[A*w[:,None],0.3*np.eye(2*m)],np.r_[y*w,np.zeros(2*m)],rcond=None)[0]
    return lambda a,b: terms(a,b)@p
def rot(q): 
    w,x,y,z=(q/np.linalg.norm(q,axis=-1,keepdims=True)).T; return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],-1).reshape(-1,3,3)
rng=np.random.default_rng(5); mol={k:X["one"+k][:,1:]*B for k in "wc"}; Z={k:X["one"+k][:,0] for k in "wc"}
def centre(k,x): m=np.array([{8:15.995,1:1.008,6:12.0}[int(z)] for z in Z[k]]); return (m[:,None]*x).sum(-2)/m.sum()
def coefficient(u,p,kind,N=2000000):
    """The law's own, to R1, by r stratified and orientations at random."""
    a0,b0=(mol[k]-centre(k,mol[k]) for k in kind); S=np.zeros((len(T),2)); n=0
    for _ in range(N//100000):
        r=R0+(R1-R0)*(np.arange(100000)+rng.random(100000))/100000; a=np.einsum("nij,kj->nki",rot(rng.normal(size=(100000,4))),a0); b=np.einsum("nij,kj->nki",rot(rng.normal(size=(100000,4))),b0); b[...,2]+=r[:,None]; e=u(p,a,b); n+=1
        for j,t in enumerate(T): x=(r*r*(np.exp(-np.clip(e,-30,1e4)/(KB*t))-1)).mean(); S[j]+=x,x*x
    m=S[:,0]/n; return m,np.sqrt(np.maximum(S[:,1]/n-m*m,0)/n)
if __name__=="__main__":
    for kind in("cc","wc","ww"):
        ks=[k for k in J["pairs"] if k[:2]==kind]; E={k:solved(k) for k in ks}; na=len(mol[kind[0]])
        print(f"\n{kind}: reference "+" ".join("%8d"%x for x in REF[kind])+"   at "+", ".join(map(str,T))+" K")
        P=[i for i in ks if pbe(i) is not None]; at=lambda k:(np.array([X[i][:na,1:]*B for i in k]),np.array([X[i][na:,1:]*B for i in k])); y=np.array([pbe(i)-one[kind[0]]["pbe"]-one[kind[1]]["pbe"]-ZERO[kind] for i in P]); p,u=fit(kind,*at(P),y)
        for name in NAMES:
            k=P if name=="pbe" else [i for i in P if E[i]]; near=[i for i in k if name=="pbe" or E[i]["pbe"]-one[kind[0]]["pbe"]-one[kind[1]]["pbe"]<40]
            if len(k)<20: continue
            e=lambda k,name: np.array([E[i][name]-one[kind[0]][name]-one[kind[1]][name]-ZERO[kind] for i in k])
            if name!="pbe": y=e(k,name); d=shift(kind,*at(near),e(near,name)-e(near,"pbe"))
            v_=(lambda q,a,b: u(q,a,b)) if name=="pbe" else (lambda q,a,b: u(q,a,b)+d(a,b)); a,b=at(k); v=v_(p,a,b); r,w=(np.array([J["pairs"][i][x] for i in k]) for x in("r","drawn"))
            m,dm=coefficient(v_,p,kind); far=r>7; out=[]
            for j,t in enumerate(T):
                f,g=(np.exp(-np.clip(x,-30,1e4)/(KB*t))-1 for x in(y,v)); z=r*r*(f-g)/w; c=(f/w*r**6)[far].sum()/(1/w)[far].sum()
                out.append((CM3*(2*np.pi*R0**3/3-2*np.pi*(R1-R0)*(m[j]+z.mean())-2*np.pi*c/(3*R1**3)),CM3*2*np.pi*(R1-R0)*np.hypot(dm[j],z.std(ddof=1)/len(z)**.5)))
            near=y<20; print(f"  {name:8s}{len(k):4d} "+" ".join("%7.0f+-%-3.0f"%o for o in out)+"  deepest %.2f, law off by %.2f"%(y.min(),np.sqrt(np.mean((v-y)[near&(y<5)]**2))))
