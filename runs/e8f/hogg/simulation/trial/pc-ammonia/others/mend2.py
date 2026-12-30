# What asking leaves out: of a molecule alone, by its shape; and between molecules. Writes said-X with it put back.
import os,sys,shutil,statistics as st,re
import math
S='WORK/';K=627.5095
def rd(p):
    e=None;o={}
    for l in open(p):
        w=l.split()
        if w and w[0]=='energy':e=float(w[1])
        if w and w[0]=='other':o[w[1]]=float(w[2])
    return e,o
def boxes(p):
    L=open(p).read().split('\n');i=0;d={}
    while i<len(L):
        w=L[i].split()
        if not w:i+=1;continue
        n=int(w[3]);d[w[1]]=(float(w[2]),[list(map(float,x.split()[1:])) for x in L[i+1:i+1+n]]);i+=n+1
    return d
def feat(q,e=0):
    v=[[r[k]-q[0][k]-(e*round((r[k]-q[0][k])/e) if e else 0) for k in range(3)] for r in q]
    a=[1-1.94/math.dist(v[0],v[i]) for i in(1,2,3)];c=[1-3.1/math.dist(v[i],v[j]) for i,j in((1,2),(1,3),(2,3))]
    return [1,sum(a),sum(c),sum(x*x for x in a)]
def fit(X,y):
    n=len(X[0]);A=[[sum(r[i]*r[j] for r in X) for j in range(n)]+[sum(r[i]*t for r,t in zip(X,y))] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(A[r][i]));A[i],A[p]=A[p],A[i]
        for r in range(n):
            if r!=i:
                f=A[r][i]/A[i][i];A[r]=[x-f*z for x,z in zip(A[r],A[i])]
    return [A[i][n]/A[i][i] for i in range(n)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
A='/home/user/phys/runs/e8f/hogg/simulation/trial/pc-ammonia/'
shutil.rmtree('all',ignore_errors=True);shutil.copytree('in/ammonia-said','all')
own=boxes('/home/user/phys/runs/e8f/hogg/spread/ammonia-own.txt');last=boxes(A+'last.txt');mol=boxes(A+'molecules.txt')
dens={l.split()[0]:float(l.split()[1].split('-')[1]) for l in open(A+'last.conditions') if l.strip()}
for x in('df1','optb88','rev-df2'):
    X=[];y=[];O={}
    for n in own:
        a,o=rd('in/ammonia-own-df2/%s.txt'%n);b,_=rd('in/ammonia-own-%s/%s.txt'%(x,n));O[n]=(b-a-o[x])*K;X.append(feat(own[n][1]));y.append(O[n])
    c=fit(X,y);print(x,'alone: mean %.3f sd %.3f, fit off by %.4f'%(st.mean(y),st.pstdev(y),st.pstdev([dot(c,r)-t for r,t in zip(X,y)])))
    dl=[]
    for b in('l04','l08','l12','l18','l22','l26'):
        p='in/ammonia-%s/%s.txt'%(x,b)
        if not(os.path.exists(p) and os.path.exists('in/ammonia-said/%s.txt'%b)):continue
        a,o=rd('in/ammonia-said/%s.txt'%b);e,_=rd(p);own8=sum(O['%s_%d'%(b,i)] for i in range(8))
        v=((e-a-o[x])*K-own8)/8;dl.append((v,dens[b]));print('   %s %.3f g/cm3: between, solved less asked %+.4f; its molecules alone %.3f'%(b,dens[b],v,own8/8))
    if not dl:continue
    s=sum(v*d for v,d in dl)/sum(d*d for v,d in dl);print('  = %.4f by the density, off by %.4f'%(s,st.pstdev([v-s*d for v,d in dl])))
    D='all'
    for f in os.listdir(D):
        n=f[:-4]
        if n in mol:t=dot(c,feat(mol[n][1]))
        else:
            e,at=last[n];t=sum(dot(c,feat(at[4*i:4*i+4],e)) for i in range(len(at)//4))+s*dens[n]*len(at)/4
        q=open(D+'/'+f).read();q=re.sub(r'(other %s )(\S+)'%re.escape(x),lambda m:m.group(1)+'%.12f'%(float(m.group(2))+t/K),q);open(D+'/'+f,'w').write(q)
