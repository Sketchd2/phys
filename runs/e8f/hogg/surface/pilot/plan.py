"""The pilot's arrangements: 30 boxes of 8 waters to learn from, 10 to test on
(chains the learning ones never saw), and lone molecules bent and stretched as
the boxes' are. Taken from the stand-in's liquid (`../data.py`): it only says
where the nuclei are. Run from a directory holding d8.npz and t8.npz."""
import numpy as np, sys
B=0.529177210903; out=sys.argv[1]; rng=np.random.default_rng(17)
def write(f,ident,R,L):
    f.write(f"box {ident} {L/B:.10f} {len(R)}\n")
    for i,x in enumerate(R): f.write("%d %.10f %.10f %.10f\n"%((8 if i%3==0 else 1),*(x/B)))
d,t=np.load("d8.npz"),np.load("t8.npz"); chosen=[]
with open(f"{out}/boxes.txt","w") as f:
    # ten at each temperature, each from its own chain or far along it
    k=0
    for T in (300.,400.,600.):
        idx=np.where(d["T"]==T)[0]
        for i in idx[np.linspace(0,len(idx)-1,10).astype(int)]: write(f,f"train{k:02d}",d["R"][i],float(d["L"])); chosen.append(d["R"][i]); k+=1
    k=0
    for T in (300.,400.):
        idx=np.where(t["T"]==T)[0]
        for i in idx[np.linspace(0,len(idx)-1,5).astype(int)]: write(f,f"test{k:02d}",t["R"][i],float(t["L"])); chosen.append(t["R"][i]); k+=1
# lone molecules: a grid in the two bonds and the angle a little past every one in the boxes
X=np.array(chosen).reshape(-1,3,3); u,v=X[:,1]-X[:,0],X[:,2]-X[:,0]; a,b=np.linalg.norm(u,axis=1),np.linalg.norm(v,axis=1); th=np.arccos((u*v).sum(1)/a/b)
print("bonds",a.min(),b.min(),max(a.max(),b.max()),"angle",np.degrees([th.min(),th.max()]))
lo,hi=min(a.min(),b.min())-0.01,max(a.max(),b.max())+0.01; c=lambda n:(1-np.cos(np.pi*(np.arange(n)+.5)/n))/2
r=lo+(hi-lo)*c(6); q=(th.min()-.03)+(th.max()-th.min()+.06)*c(5); n=0
with open(f"{out}/lone.txt","w") as f:
    for i in range(6):
        for j in range(i+1):
            for w in q: write(f,f"lone{n:03d}",np.array([[0,0,0],[r[i],0,0],[r[j]*np.cos(w),r[j]*np.sin(w),0]]),0.0); n+=1
print(n,"lone molecules")
