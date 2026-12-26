"""How should the picoseconds be shared among the states? What a Gaussian process does not know depends only on where the runs are and
how noisy they are, not on what they found; so the sharing can be worked out before any run (`states.py` has the fit).
    share.py"""
from states import *; import os
class Doubt:
    def __init__(s,S,p): s.S,s.p=S,p; s.X=np.array([(1000/T,r,0) for T,r in S]+[(1000/T,r,1) for T,r in S]+[(1000/T,0.,2) for T in (400.,500.,700.,1000.)]); s.K=Fit.K(s.X,s.X,p)
    def of(s,ps,Q):
        """Standard errors of the free energy, kcal/mol a water, at the (T, rho) of Q, with ps picoseconds at each state."""
        e=[];z=[]
        for (T,r),q in zip(s.S,ps): u,pr=noise(T,q,rho=r); e.append(u/(1000*R)); z.append(pr*BAR/(r*R*T))
        N=np.array(e+z+[abs(b2(t))*.03+.05 for t in (400.,500.,700.,1000.)])**2+1e-10; X=np.array([(1000/T,r,3) for T,r in Q]); k=Fit.K(X,s.X,s.p); v=np.diag(Fit.K(X,X,s.p))-np.einsum("ij,ji->i",k,np.linalg.solve(s.K+np.diag(N),k.T)); return np.sqrt(np.maximum(v,0))*R*np.array([T for T,_ in Q])
if __name__=="__main__":
    d=designs(); F=run(d["21: and another liquid temperature"],1e6,0); Q=[(373.,.958),(273.,1.0)]; print("kernel",np.exp(F.p).round(2))
    for n,S in d.items():
        D=Doubt(S,F.p)
        for total in (600.,2000.):
            w=np.full(len(S),1/len(S)); a=D.of(w*total,Q)
            for it in range(60):                                                    # move time to where it takes most off
                g=np.array([((D.of(total*(w*np.where(np.arange(len(S))==i,1.3,1)),Q)**2)/a**2).sum() for i in range(len(S))]); b=(D.of(total*w,Q)**2/a**2).sum(); w=np.maximum(w*(np.maximum(b-g,1e-9)/(.3*w))**.5,2e-3); w/=w.sum()
            b=D.of(w*total,Q); print("%-44s %5.0f ps in all, equal shares: %.3f kcal/mol at 373 K (boiling %.1f K), %.3f at 273 K (freezing %.0f K); best shares: %.3f (%.1f K), %.3f (%.0f K)"%(n,total,a[0],a[0]/.026,a[1],a[1]/.00526,b[0],b[0]/.026,b[1],b[1]/.00526)); 
        print("   shares, %:"," ".join("%g:%g=%.0f"%(T,r,100*x) for (T,r),x in zip(S,w)),flush=True)
