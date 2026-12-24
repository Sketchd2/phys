"""Pairs of rigid molecules for the second virial coefficient, water and carbon
dioxide and the two mixed: B2 = -2 pi int r^2 <exp(-u/kT) - 1> dr. Drawn half
evenly in distance and angle, half towards where a crude guess at the pair
energy says the integrand is large at 500 K. The guess decides only where to
look: each pair carries the density it was drawn from, so it cannot bias the
answer."""
import sys,json,re,glob,numpy as np
sys.path.insert(0,"/tmp/claude-0/s/852951123482/scratchpad/surf"); import os; os.chdir("/tmp/claude-0/s/852951123482/scratchpad/surf"); os.environ["LONE"]="/home/user/phys/runs/e8f/hogg/surface/pilot/lone"
from pilot import lone; import jax,jax.numpy as jnp
from scipy.optimize import minimize
B=0.529177210903; out=sys.argv[1]; rng=np.random.default_rng(24)
def w(p): return np.array([[0,0,0],[p[0]*np.sin(p[1]/2),0,p[0]*np.cos(p[1]/2)],[-p[0]*np.sin(p[1]/2),0,p[0]*np.cos(p[1]/2)]])
m=minimize(lambda p:float(lone(jnp.array(w(p)))),[.97,1.82],method="Nelder-Mead",options=dict(xatol=1e-5,fatol=1e-7)); print("water: O-H %.4f A, angle %.2f"%(m.x[0],np.degrees(m.x[1])))
r=np.array([2.17,2.20,2.23,2.26]); e=np.array([float(re.search(r"energy (\S+)",open(f"../cl/c{k}.txt").read())[1]) for k in range(4)]); c=np.polyfit(r,e,3); x=np.roots(np.polyder(c)); rc=float([y.real for y in x if abs(y.imag)<1e-9 and 2.1<y.real<2.35][0]); print("carbon dioxide: C-O %.4f A"%(rc*B))
def mol(X,m): X=np.array(X); return X-(np.array(m)[:,None]*X).sum(0)/sum(m)
M=dict(w=([8,1,1],mol(w(m.x),[15.999,1.008,1.008]),[-.82,.41,.41],[(3.17,.155),(0.5,0),(0.5,0)]),c=([6,8,8],mol([[0,0,0],[0,0,rc*B],[0,0,-rc*B]],[12.011,15.999,15.999]),[.7,-.35,-.35],[(2.8,.054),(3.05,.157),(3.05,.157)]))
def rot(n): q=rng.normal(size=(n,4)); q/=np.linalg.norm(q,axis=1)[:,None]; a,b,c,d=q.T; return np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],1).reshape(-1,3,3)
kT=.0019872*500; R0,R1=2.0,9.0
def guess(A,Bm,X,Y):
    u=0
    for i in range(3):
        for j in range(3):
            d=np.linalg.norm(X[:,i]-Y[:,j],axis=1); s=(A[3][i][0]+Bm[3][j][0])/2; ee=(A[3][i][1]*Bm[3][j][1])**.5; u=u+332.06*A[2][i]*Bm[2][j]/np.maximum(d,.8)+4*ee*((s/d)**12-(s/d)**6)
    return np.clip(u,-12,60)
info={}
with open(out+"/pairs.txt","w") as f:
    for kind in("ww","wc","cc"):
        A,C=M[kind[0]],M[kind[1]]; n=300; N=400000; rr=R0+(R1-R0)*rng.random(N); X=np.einsum("nij,kj->nki",rot(N),A[1]); Y=np.einsum("nij,kj->nki",rot(N),C[1]); Y[:,:,2]+=rr[:,None]
        g=rr**2*np.abs(np.exp(-guess(A,C,X,Y)/kT)-1); g/=g.mean(); p=.5+.5*g  # density relative to even drawing
        k=rng.choice(N,n,replace=False,p=p/p.sum())
        for t,i in enumerate(k):
            f.write(f"box {kind}{t:03d} 0 6\n"+"".join("%d %.10f %.10f %.10f\n"%(z,*(v/B)) for z,v in zip(A[0]+C[0],np.concatenate([X[i],Y[i]])))); info[f"{kind}{t:03d}"]=dict(r=float(rr[i]),drawn=float(p[i]))
    for kk in "wc": f.write(f"box one{kk} 0 3\n"+"".join("%d %.10f %.10f %.10f\n"%(z,*(v/B)) for z,v in zip(M[kk][0],M[kk][1])))
json.dump(dict(R0=R0,R1=R1,pairs=info),open(out+"/pairs.json","w")); print(len(info),"pairs")
