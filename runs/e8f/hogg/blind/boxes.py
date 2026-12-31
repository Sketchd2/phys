# What each functional has between the molecules of the trial's boxes, less vdW-DF2's, kcal/mol a molecule, asked on vdW-DF2's density:
# the answer that pairs and threes have to add up to. `boxes.py SAID MOLECULES LAST ATOMS BOX..`
import sys,math,numpy as np,os
K=627.509474
from groups import boxes
def rd(p):
    o={}
    for l in open(p):
        w=l.split()
        if w and w[0]=='energy':o['']=float(w[1])
        if w and w[0]=='other':o[w[1]]=float(w[2])
    return o
def feat(q,e=0):
    n=len(q);v=[[r[k]-q[0][k]-(e*round((r[k]-q[0][k])/e) if e else 0) for k in(1,2,3)] for r in q]
    a=[1-1.9/math.dist(v[0],v[i]) for i in range(1,n)];c=[1-3.0/math.dist(v[i],v[j]) for i in range(1,n) for j in range(1,i)]
    s=sum;f=[1,s(a),s(c),s(x*x for x in a),s(a)**2,s(x**3 for x in a),s(a)*s(c),s(x*x for x in c),s(x**4 for x in a),s(a)**3]
    return f
def between(said,mols,last,each,names):
    M=boxes(mols);L=boxes(last);which=[f for f in rd('%s/%s.txt'%(said,names[0])) if f];got=[m for m in M if os.path.exists('%s/%s.txt'%(said,m))]
    X=np.array([feat(M[m][1]) for m in got]);out={}
    E=np.array([rd('%s/%s.txt'%(said,m))[''] for m in got]);w=1/(1+((E-E.min())*K/5)**2)
    for f in which:
        y=np.array([rd('%s/%s.txt'%(said,m))[f] for m in got])*K;c,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=1e-10);low=(E-E.min())*K<12;off=np.std((X@c-y)[low])
        r=[]
        for b in names:
            e,at=L[b];n=len(at)//each
            r.append((rd('%s/%s.txt'%(said,b))[f]*K-sum(np.dot(c,feat(at[each*i:each*(i+1)],e)) for i in range(n)))/n)
        out[f]=(r,off)
    return out
if __name__=='__main__':
    for f,(r,off) in between(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),sys.argv[5:]).items():print('%-9s'%f,' '.join('%7.3f'%x for x in r),'  mean %7.3f   the molecule alone fitted to %.4f'%(sum(r)/len(r),off))
