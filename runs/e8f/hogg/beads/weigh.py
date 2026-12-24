import numpy as np; KB=0.0019872041; P=32
names=[(c,q) for c in("lone","charges") for q in(1,3,5,9)]+[("every","32")]; base=2
def load(T,s): return np.load(f"s-{T}-{s}.npy")
def mean(d,k,T,drop=None):
    w=-(d[:,k,0]-d[:,base,0])/(P*KB*T); w=np.exp(w-w.max()); return (w*d[:,k,1]).sum()/w.sum(), w.sum()**2/(w**2).sum()/len(w)
A,B=load(300,1),load(350,2); print("frames",len(A),len(B)); K=10
def jack(f,n):   # leave out one block in K
    x=np.array([f(np.r_[0:i*n//K,(i+1)*n//K:n]) for i in range(K)]); return np.sqrt((K-1)*((x-x.mean())**2).mean())
r=names.index(("every","32"))
for k,nm in enumerate(names):
    a,ea=mean(A,k,300); b,eb=mean(B,k,350); da=lambda i:mean(A[i],k,300)[0]-mean(A[i],r,300)[0]; db=lambda i:mean(B[i],k,350)[0]-mean(B[i],r,350)[0]
    D3,D5=a-mean(A,r,300)[0],b-mean(B,r,350)[0]; e3,e5=jack(da,len(A)),jack(db,len(B))
    print("%-8s %-3s E300 %.3f E350 %.3f | off the full: %+.3f +- %.3f, %+.3f +- %.3f | dU/dT %.2f, off %+.2f +- %.2f cal/mol/K | frames that count %.2f"%(*nm,a,b,D3,e3,D5,e5,(b-a)/.05,(D5-D3)/.05,np.hypot(e3,e5)/.05,min(ea,eb)))
