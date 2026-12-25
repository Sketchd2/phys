"""Two sets of small solves that go with the hundred boxes: lone molecules as far as a quantum bond reaches (their own
energy is taken off before anything is learned), and threes cut out of the boxes, to ask whether clusters teach what a
box does for less.   small.py BOXES.txt OUTDIR"""
import sys,numpy as np
B=0.529177210903; L=open(sys.argv[1]).read().split("\n"); i=0; W={}
while i<len(L) and L[i]:
    _,k,e,n=L[i].split(); n=int(n); W[k]=(float(e),np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+1+n]])); i+=1+n
def write(f,k,R):
    f.write(f"box {k} 0 {len(R)}\n"); [f.write("%d %.10f %.10f %.10f\n"%((8 if j%3==0 else 1),*x)) for j,x in enumerate(R)]
X=np.concatenate([r.reshape(-1,3,3) for _,r in W.values()]); u,v=X[:,1]-X[:,0],X[:,2]-X[:,0]; a,b=(np.linalg.norm(x,axis=1) for x in (u,v)); t=np.degrees(np.arccos((u*v).sum(1)/a/b))
print("bonds in the boxes %.3f to %.3f A, angles %.0f to %.0f"%(min(a.min(),b.min())*B,max(a.max(),b.max())*B,t.min(),t.max()))
ch=lambda lo,hi,n:lo+(hi-lo)*(1-np.cos(np.pi*(np.arange(n)+.5)/n))/2; r=ch(0.74,1.36,8)/B; q=np.radians(ch(70,145,7)); n=0
with open(sys.argv[2]+"/lone.txt","w") as f:
    for i in range(8):
        for j in range(i+1):
            for w in q: write(f,f"m{n:03d}",np.array([[0,0,0],[r[i],0,0],[r[j]*np.cos(w),r[j]*np.sin(w),0]])); n+=1
print(n,"lone molecules"); rng=np.random.default_rng(5); n=0
with open(sys.argv[2]+"/threes.txt","w") as f:
    for k,(e,R) in W.items():
        for c in rng.permutation(8)[:4]:
            # the two of its nearest four that chance picks, each at its nearest image
            Q=R.reshape(8,3,3); d=Q[:,0]-Q[c,0]; s=-e*np.round(d/e); near=[m for m in np.argsort(np.linalg.norm(d+s,axis=1)) if m!=c][:4]; p=rng.permutation(near)[:2]
            write(f,f"t{n:03d}",np.concatenate([Q[c]]+[Q[m]+s[m] for m in p])-Q[c,0]); n+=1
print(n,"threes")
