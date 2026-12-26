"""How many electron solves does the correction at the end need? (`../children/simulation.md`, 3)

One network stands for the surface (A), another for the electrons (B); the electrons' difference is D = E_B - E_A over the
box, a mean over the ring's beads. A truth between them, A + x (B - A), has its difference x D: so one pair of networks serves every
size of error s (the standard deviation of x D over kT), and the exact answer is known from all the arrangements of both
ends (Bennett's estimate for x = 1, and from A's arrangements alone where they reach).
    correct.py NETA NETB RA/x-*.npz ... [-- RB/x-*.npz ...]"""
import sys,os; from ring import *
rng=np.random.default_rng(5)
def differences(A,B,f):
    z=np.load(f); Y,L=z["Y"],float(z["L"]); t,b,q,n,_=Y.shape; o=[]
    for k in range(t): x=Y[k].reshape(b*q,n,3); o.append(((B(x,L)[0]-A(x,L)[0]).reshape(b,q)).mean(1))
    return np.array(o),float(z["T"]),n//3,z["net"].mean(2)+z["known"].mean(2)          # (times, copies), kcal/mol a box
def bennett(d,e):
    """beta F_B - beta F_A from D/kT on A's arrangements (d) and on B's (e), as many of each."""
    lo,hi=-300.,300.; m=np.log(len(d)/len(e))
    for _ in range(80):
        c=(lo+hi)/2; g=(1/(1+np.exp(np.clip(m+d-c,-500,500)))).sum()-(1/(1+np.exp(np.clip(-m-e+c,-500,500)))).sum(); lo,hi=(lo,c) if g>0 else (c,hi)
    return c
one=lambda d:d.mean(-1); two=lambda d:d.mean(-1)-d.var(-1,ddof=1)/2
def three(d): m=d.min(-1); return m-np.log(np.exp(-(d-m[...,None])).mean(-1))
def draw(d,n,k=4000): return d[rng.integers(len(d),size=(k,n))]
def eff(D):
    """Time, in stored samples, over which D forgets itself: twice the integrated autocorrelation."""
    x=D-D.mean(); t=len(x); c=[(x[:t-k]*x[k:]).mean()/x.var() for k in range(t//3)]; s=1.
    for v in c[1:]:
        if v<.05: break
        s+=2*v
    return s
if __name__=="__main__":
    A,B=Net(sys.argv[1]),Net(sys.argv[2]); fs=sys.argv[3:]; other=fs[fs.index("--")+1:] if "--" in fs else []; fs=fs[:fs.index("--")] if "--" in fs else fs; rb={os.path.basename(f):f for f in other}
    for f in fs:
        D,T,nw,U=differences(A,B,f); k=KB*T; d=D.reshape(-1)/k; s=d.std(); print(f"\n{T:.0f} K, {nw} waters, {len(d)} arrangements: D {D.mean()/nw:+.3f} kcal/mol a water, scatter {D.std():.2f} a box = {s:.2f} kT = {1000*D.std()/EV/(3*nw):.2f} meV an atom; skew {((d-d.mean())**3).mean()/s**3:+.2f}; forgets in {eff(D)*.1:.1f} ps; correlation with the box's energy {np.corrcoef(D.ravel(),U.ravel())[0,1]:+.2f}")
        halves=[two(x.reshape(-1)/k) for x in np.array_split(D,4)]; ref=two(d); print("  free energy moved, kT a box: second order %.2f +- %.2f, exponential %.2f"%(ref,np.std(halves,ddof=1)/2,three(d)))
        if os.path.basename(f) in rb:
            E,*_=differences(A,B,rb[os.path.basename(f)]); e=E.reshape(-1)/k; ref=bennett(d,e); print("  on B's own arrangements: mean %.2f, scatter %.2f kT; both ends (Bennett) %.2f; the mean of the two means %.2f"%(e.mean(),e.std(),ref,(e.mean()+d.mean())/2))
        print("   s (kT)   solves   first order: off by, scatter |  second order |  exponential      (kT a box; one kT here is %.3f kcal/mol a water)"%(k/nw))
        for S_ in (1,2,3,4):
            x=S_/s; exact=three(x*d) if S_<=1.5 else two(x*d); src=""
            if os.path.basename(f) in rb and abs(x-1)<.02: exact=ref
            for n in (6,12,24,48):
                q=x*draw(d,n); r=[(g(q).mean()-exact,g(q).std()) for g in (one,two,three)]; print("   %4.0f %8d       %+6.2f %6.2f         | %+5.2f %5.2f   | %+5.2f %5.2f"%(S_,n,*sum(map(list,r),[])))
