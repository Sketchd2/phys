"""The last correction: what the electrons say of the large network, on boxes drawn from the small network's own runs, on top of what `corrected.py` says of the small one.
    electrons.py STUDENT.npz LONE_RESULTS NET CORRECTED.log CONDITIONS SETS -- OUT..
CORRECTED.log: `corrected.py`'s print for the same student and network. CONDITIONS: a line `ID T-RHO ...` a box; SETS: `sets.py`'s files of those boxes solved. With D1 the network less the small one and
D2 the electrons less the network, the free energy moves by <D1 + D2> - var(D1 + D2)/2kT: D1's part from its many arrangements, D2's mean by state, its variance and what the two share from all the
boxes together, each about its own state's mean."""
import sys,os,re; k=sys.argv.index("--"); NET,LOG,COND,SETS=sys.argv[3:k]; OUTS=sys.argv[k+1:]; sys.argv=[sys.argv[0],sys.argv[1],sys.argv[2],NET]+["x","--"]+OUTS
H=os.path.dirname(os.path.abspath(__file__)); own=open(H+"/corrected.py").read(); exec(own[:own.index("rows=[]")])
from ase.io import read as rd
one=[(float(m[1]),float(m[2]),float(m[3])/(R*float(m[1])),float(m[4])/(R*float(m[1]))) for m in re.finditer(r"^\s+(\d+) K ([\d.]+): D .*free energy moved ([-+][\d.]+) \+- ([\d.]+)",open(LOG).read(),re.M)]
b_={}
for l in open(COND):
    i,s=l.split()[:2]; f=f"{SETS}/{i}.xyz"
    if not os.path.exists(f): continue
    q=rd(f); L=q.cell[0,0]; x=q.positions; t=float(s.split("-")[0]); net=T_[0](x[None],L)[0][0]; b_.setdefault(s,[]).append((q.info["net"] if "net" in q.info else None,q,L,x,t,net))
from mace.calculators import MACECalculator; M_=MACECalculator(model_paths=NET,device="cpu",default_dtype="float64"); d1,d2,by=[],[],{}
for s,v in b_.items():
    A=[]; B=[]
    for _,q,L,x,t,net in v:
        w=q.copy(); w.calc=M_; B.append((q.info["REF_energy"]-w.get_potential_energy())/(8.61733e-5*t)); A.append((net-small(L,x))/(R*t))
    A,B=np.array(A),np.array(B); by[s]=(t,float(s.split("-")[1]),B.mean(),len(B)); d1+=list(A-A.mean()); d2+=list(B-B.mean())
d1,d2=np.array(d1),np.array(d2); nu=len(d1)-len(by); v2=(d2**2).sum()/nu; cv=(d1*d2).sum()/nu; print("electrons less network: scatter %.2f kT a box, shared with the small one's miss %+.3f of %.2f x %.2f"%(v2**.5,cv,((d1**2).sum()/nu)**.5,v2**.5))
n=8; two=np.array([(t,r,(m-v2/2-cv)/n,(v2/c)**.5/n) for t,r,m,c in by.values()])
for t,r,q,e in two: print("  %4.0f K %.3f: free energy moved %+.3f +- %.3f kcal/mol a water"%(t,r,q*R*t,e*R*t))
exec(own[own.index("class Moved"):own.index("say=")])
def moved(F,C_,y): global C; C=C_; return Moved(F,y)
one=np.array(one); say="boils at %.1f K (1 atm), %.1f K (10 bar); g/cm3 at 1 bar %.3f (300 K), %.3f (373 K); heat of vaporisation at 373 K %.2f kcal/mol"
def both(F,z=None):
    g=(lambda c:c[:,2]) if z is None else (lambda c:c[:,2]+c[:,3]*z.normal(size=len(c))); M=moved(F,one,g(one)); return moved(M,two,g(two))
print("as it was run:       "+say%tell(F)); print("on the large network: "+say%tell(moved(F,one,one[:,2]))); print("on the electrons:     "+say%tell(both(F))); rng=np.random.default_rng(0)
J=np.array([tell(both(fit(rng,F.p),rng)) for _ in range(20)]); print("drawn again within the errors: +- %.1f, %.1f K; %.3f, %.3f; %.2f; came to nothing in %d of 20"%(*np.nanstd(J,0,ddof=1),np.isnan(J).any(1).sum()))
