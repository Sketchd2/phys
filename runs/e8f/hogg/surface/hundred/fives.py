"""Fives cut out of the boxes: a molecule and its nearest four, two from each box.   fives.py BOXES.txt OUT.txt"""
import sys,numpy as np
L=open(sys.argv[1]).read().split("\n"); i=0; n=0; rng=np.random.default_rng(6); per=[[],[]]
while i<len(L) and L[i]:
    _,k,e,m=L[i].split(); e=float(e); Q=np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+25]]).reshape(8,3,3); i+=25
    for j,c in enumerate(rng.permutation(8)[:2]):
        d=Q[:,0]-Q[c,0]; s=-e*np.round(d/e); near=[a for a in np.argsort(np.linalg.norm(d+s,axis=1)) if a!=c][:4]
        per[j].append((k,np.concatenate([Q[c]]+[Q[a]+s[a] for a in near])-Q[c,0]))
with open(sys.argv[2],"w") as f:
    for k,R in per[0]+per[1]:
        f.write(f"box v{n:02d} 0 15\n"); [f.write("%d %.10f %.10f %.10f\n"%((8 if a%3==0 else 1),*x)) for a,x in enumerate(R)]; n+=1
print(n,"fives; v00 to v23 one from each box, v24 to v47 a second")
