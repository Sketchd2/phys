"""Which layer the row "functions too few" comes from, and how far MP2 is carried past the largest functions (`../../crease.md`). `python3 layers.py` in this directory."""
import re,os,glob,sys
import numpy as np
H='.';K=627.509474
sys.path.insert(0,H)
def read(p):
    d={}
    for l in open(p):
        w=l.split()
        if w and w[0]=='part':
            d[w[1]]={w[i]:float(w[i+1]) for i in range(2,len(w)-1) if w[i] in('hf','mp2','ccsd','triples')}
    return d
def bind(d,k):   # a pair less its molecules in the pair's functions
    tot=max(d,key=len);return K*(d[tot][k]-sum(d[x][k] for x in d if len(x)==1))
m={n:{l.split()[0]:float(l.split()[1]) for l in open(f'{H}/{n}-counts.txt') if l[0]!='#'} for n in('water','ammonia')}
kk={'water':.0256,'ammonia':.0223}
for n in('water','ammonia'):
    tot=np.zeros(3);by={}
    for p in sorted(glob.glob(f'{H}/results/{n}-fine3/*.txt')):
        i=os.path.basename(p);q=f'{H}/results/{n}-full/{i}'
        if not os.path.exists(q):continue
        a,b=read(p),read(q);r=[]
        for d in(b,a):
            r.append([bind(d,'mp2'),bind(d,'ccsd')-bind(d,'mp2'),bind(d,'triples')])
        x=np.array(r[1])-r[0];by.setdefault(i[:2],[]).append(x);print(n,i[:4],'top2: mp2 %.3f ccsd-mp2 %.3f (T) %.3f | top3 less top2: mp2 %+.4f ccsd-mp2 %+.4f (T) %+.4f'%(*r[0],*x))
    for k,v in by.items():tot+=m[n][k]*np.mean(v,0)
    print(n,'over all pairs of a molecule, kcal/mol: mp2 %+.3f ccsd-mp2 %+.3f (T) %+.3f  in K: %+.1f %+.1f %+.1f'%(*tot,*(tot/kk[n])))

print()
import numpy as np,count as c,io,contextlib
for n,kk in(('water',.0256),('ammonia',.0223)):
    r4,*rest=c.wider(n);print(n,'r4',r4,rest)
    m=c.counts(n);tot=np.zeros(4);var=0
    T,B,fine=c.OURS[n];s=B/T['df2'];print('kcal/mol a kelvin',s)
    for k in('p0','p1','p2','p3'):
        x=[]
        for p in sorted(glob.glob(f'stage1/results/{n}-top3/{k}*.txt')):
            q=p.replace('top3','top2')
            if not os.path.exists(q):continue
            a,b=c.held(q),c.held(p);d=(b[1]-b[0])-(a[1]-a[0]);x.append([b[0]-a[0],d,8/19*d,r4*d])
        x=np.array(x);w=m[k]*x.mean(0)
        if k=='p3':
            e=c.EDGE[n];t=e[1]**-3/(e[0]**-3-e[1]**-3);w=w*(1+t)
        tot+=w;print('  ',k,len(x),np.round(x.mean(0),4),'x count',np.round(w,3))
    print('  hf top2->3, mp2 top2->3, beyond top3 by the cube, and the wider share: kcal/mol',np.round(tot,3),' K',np.round(tot/s,1))
