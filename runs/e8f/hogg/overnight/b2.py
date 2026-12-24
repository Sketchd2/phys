"""The second virial coefficient of water, carbon dioxide and the two together
from the pairs' energies (`README.md` has the estimator). b2.py RESULTS-DIR.
Rigid molecules, classical nuclei, cm3/mol; errors by resampling the pairs."""
import sys,re,json,os,numpy as np
D=os.path.dirname(os.path.abspath(__file__)); J=json.load(open(D+"/pairs.json")); R0,R1=J["R0"],J["R1"]; KB=0.0019872041; CM3=0.602214
def energy(i,alone=None):
    """kcal/mol. A pair whose solve did not settle counts only if it is far up the
    wall (100 kcal/mol over the two alone), where its weight is nothing."""
    t=open(f"{sys.argv[1]}/{i}.txt").read(); e=float(re.search(r"^energy (\S+)",t,re.M)[1])*627.5095
    if not re.search(r"^converged true",t,re.M): assert alone is not None and e-alone>100,i; print("  not settled, taken as a wall:",i,"%.0f kcal/mol up"%(e-alone))
    return e
def terms(r,u,w,T):
    """The integral to R1 pair by pair, and the tail as C/r^6 fitted beyond 7."""
    f=np.exp(-u/(KB*T))-1; far=r>7; c=(f/w*r**6)[far].sum()/(1/w)[far].sum(); return 2*np.pi*R0**3/3-2*np.pi*(R1-R0)*np.mean(r*r*f/w)-2*np.pi*c/(3*R1**3)
if __name__=="__main__":
    one={k:energy("one"+k) for k in "wc"}; rng=np.random.default_rng(1)
    for kind in("ww","wc","cc"):
        k=[i for i in J["pairs"] if i[:2]==kind and os.path.exists(f"{sys.argv[1]}/{i}.txt")]
        if len(k)<20: continue
        r,w=(np.array([J["pairs"][i][x] for i in k]) for x in("r","drawn")); alone=one[kind[0]]+one[kind[1]]; u=np.array([energy(i,alone) for i in k])-alone; print(kind,len(k),"pairs, lowest %.2f kcal/mol at %.2f A"%(u.min(),r[u.argmin()]))
        for T in(300,400,600,800,1200,2000,3000):
            b=[terms(r[s],u[s],w[s],T) for s in rng.integers(len(k),size=(400,len(k)))]; print("  %5d K  B2 %9.1f +- %.1f"%(T,terms(r,u,w,T)*CM3,np.std(b)*CM3))
