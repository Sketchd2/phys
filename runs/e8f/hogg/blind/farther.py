# The threes `groups.py` left out: two molecules in touch and a third in the second shell of either and in touch with neither. Added on
# 30 December after the known-answer check had failed without them, and before anything was held against a measured number. `farther.py`
# writes NAME-farther.txt and farther-counts.txt.
import math,random,itertools
from groups import boxes,molecules,moved,far,KIND,H
count=open('farther-counts.txt','w')
for name,(each,which,edge,_) in KIND.items():
    D=boxes(H+'simulation/trial/pc-%s/last.txt'%name);R=random.Random(20261231);got=[]
    for b in which:
        e,at=D[b];M=molecules(e,at,each);all_=[(k,t,moved(M[k],[e*x for x in t])) for k in range(len(M)) for t in itertools.product((-2,-1,0,1,2),repeat=3)]
        for i,m in enumerate(M):
            ring=[(far(m,o),o) for k,t,o in all_ if (k,t)!=(i,(0,0,0)) and far(m,o)<edge[1]+edge[2]]
            for r,o in ring:
                if r>=edge[1]:continue
                for s,p in ring:
                    q=far(o,p)
                    if s>=edge[1] and q>=edge[1] and min(s,q)<edge[2]:got.append((s+q,b,[m,o,p]))
    print(name,'threes farther a molecule',len(got)/2/(8*len(which)),file=count);got.sort(key=lambda x:x[0]);f=open(name+'-farther.txt','w')
    for q in range(8):
        g=R.choice(got[len(got)*q//8:len(got)*(q+1)//8]);print('box t2%02d 0 %d'%(q,3*each),file=f)
        for m in g[2]:
            for a in m:print('%d %.8f %.8f %.8f'%(a[0],*[a[c]-g[2][0][0][c] for c in(1,2,3)]),file=f)
