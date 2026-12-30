# what a box falls by from a cut of 0.1 to 0.05, less what its molecules alone do (by shape), kcal/mol a molecule
import sys,os,math,statistics as st,re
sys.argv=[sys.argv[0]]+sys.argv[1:]
H='/home/user/phys/runs/e8f/hogg/';S='WORK/';K=627.5095
def en(p):
    return float(re.search(r'energy (\S+)',open(p).read()).group(1))
def boxes(p):
    L=open(p).read().split('\n');i=0;d={}
    while i<len(L):
        w=L[i].split()
        if not w:i+=1;continue
        n=int(w[3]);d[w[1]]=(float(w[2]),[list(map(float,x.split()[1:])) for x in L[i+1:i+1+n]]);i+=n+1
    return d
def feat(q,e=0):
    v=[[r[k]-q[0][k]-(e*round((r[k]-q[0][k])/e) if e else 0) for k in range(3)] for r in q]
    n=len(v);a=[1-1.85/math.dist(v[0],v[i]) for i in range(1,n)];c=[1-2.95/math.dist(v[i],v[j]) for i in range(1,n) for j in range(i+1,n)]
    return [1,sum(a),sum(c),sum(x*x for x in a),sum(x*x for x in c),sum(a)**2,sum(c)**2,sum(a)*sum(c)]
def fit(X,y):
    n=len(X[0]);A=[[sum(r[i]*r[j] for r in X)+(1e-9 if i==j else 0) for j in range(n)]+[sum(r[i]*t for r,t in zip(X,y))] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(A[r][i]));A[i],A[p]=A[p],A[i]
        for r in range(n):
            if r!=i:
                f=A[r][i]/A[i][i];A[r]=[x-f*z for x,z in zip(A[r],A[i])]
    return [A[i][n]/A[i][i] for i in range(n)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
import glob
OUT={'water':S+'oth/all/','ammonia':S+'onh/all/'}
for name,per,old,oldbox,lst in(('water',3,S+'oth/said/',S+'oth/said/',H+'simulation/trial/pc-water/'),('ammonia',4,H+'spread/results-1/ammonia-said/',S+'nh/all/',H+'simulation/trial/pc-ammonia/')):
    m=boxes(lst+'molecules.txt');X=[];y=[]
    low=min(en(f) for f in glob.glob(old+'m*.txt'))
    for f in glob.glob(H+'spread/results-1/%s-cut/m*.txt'%name):
        n=os.path.basename(f)[:-4]
        if (en(old+n+'.txt')-low)*K>25:continue
        X.append(feat(m[n][1]));y.append((en(f)-en(old+n+'.txt'))*K)
    c=fit(X,y);print(name,'alone falls by %.4f (sd %.4f), fit off %.4f, %d shapes'%(st.mean(y),st.pstdev(y),st.pstdev([dot(c,r)-t for r,t in zip(X,y)]),len(y)))
    b=boxes(lst+'last.txt');dl=[];dens={l.split()[0]:float(l.split()[1].split('-')[1]) for l in open(lst+'last.conditions') if l.strip()}
    for l in('l04','l08','l12','l18','l22','l26'):
        p=S+'cut/results-6/%s-cut/%s.txt'%(name,l)
        if not os.path.exists(p):continue
        e,at=b[l];n=len(at)//per;al=st.mean(dot(c,feat(at[per*i:per*i+per],e)) for i in range(n));bx=(en(p)-en(oldbox+l+'.txt'))*K/n
        print('   %s box falls %.4f, its molecules %.4f: held less by %+.4f'%(l,bx,al,bx-al), re.search('seconds.*',open(p).read()).group(0))
        dl.append((bx-al,float(dens[l])))
    s=sum(v*d for v,d in dl)/sum(d*d for v,d in dl);print('  = %.4f by the density, off by %.4f'%(s,st.pstdev([v-s*d for v,d in dl])))
    for f in os.listdir(OUT[name]):
        n=f[:-4]
        if n in m:t=dot(c,feat(m[n][1]))
        elif n in b:
            e,at=b[n];k=len(at)//per;t=sum(dot(c,feat(at[per*i:per*i+per],e)) for i in range(k))+s*dens[n]*k
        else:continue
        q=open(OUT[name]+f).read();q=re.sub(r'other df2-fine.*\n','',q);q=q.replace('other rev-df2','other df2-fine %.12f\nother rev-df2'%(t/K),1);open(OUT[name]+f,'w').write(q)
