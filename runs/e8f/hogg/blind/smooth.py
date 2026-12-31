# How smooth is what has to be learned? What MP2 adds to Hartree-Fock for a pair, and what each functional is off by, fitted with a few powers of
# the distances between atoms, each pair foretold from all the others. rms, kcal/mol, weighed as the pairs are met (kcal/mol a molecule). `smooth.py`
import math,numpy as np
from choose import *
def data(l):
    L=open(l+'-pairs.txt').read().split('box ');G={x.split()[0]:[list(map(float,y.split())) for y in x.split('\n')[1:] if y.split()] for x in L[1:]}
    many=[float(c.split()[-1]) for c in open('counts.txt') if c.startswith(l)][:4];I=[i for k in('p0','p1','p2','p3') for i in ids(l,k)];return G,many,I
if __name__=='__main__':
  for l in('water','ammonia'):
    G,many,I=data(l);X=[];Y=[];W=[]
    for i in I:
        at=G[i];h=len(at)//2;row=[]
        for kind in((0,0),(0,1),(1,1)):
            r=[math.dist(a[1:],b[1:]) for a in at[:h] for b in at[h:] if tuple(sorted((a[0]==1,b[0]==1)))==kind]
            row+=[sum((6/x)**n for x in r) for n in(6,9)]
        X.append(row);r,hf,_=reference(l,i);p=partners('results/%s-partners/%s.txt'%(l,i));Y.append([r-hf]+[x-r for x in p]);k=int(i[1]);W.append((many[k],sum(1 for j in I if j[1]==i[1])))
    X=np.array(X);Y=np.array(Y);w=np.array([m/n for m,n in W])
    for j,name in enumerate(['MP2 less HF']+[f+' less reference' for f in F]):
        y=Y[:,j];o=[]
        for q in range(len(y)):
            keep=np.arange(len(y))!=q;s=np.sqrt(w[keep]);c=np.linalg.lstsq(X[keep]*s[:,None],y[keep]*s,rcond=1e-9)[0];o.append(y[q]-X[q]@c)
        o=np.array(o);near=[q for q in range(len(o)) if I[q][1]=='0'];mean=[y[q]-(y[near].sum()-y[q])/(len(near)-1) for q in near]
        print('%-8s %-24s nearest shell: %.3f a pair (scatter about its mean %.3f), the rest %.3f; error of the sum of this many pairs %.3f a molecule'%(l,name,np.std(o[near]),np.std(mean),np.std(np.delete(o,near)),math.sqrt(((w*o)**2).sum())))
