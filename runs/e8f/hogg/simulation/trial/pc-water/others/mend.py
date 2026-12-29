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
    a,b=[math.dist(v[0],v[i]) for i in(1,2)];c=math.dist(v[1],v[2])
    s=(1-1.83/a)+(1-1.83/b);d=(1-1.83/a)**2+(1-1.83/b)**2
    return [1,s,1-2.9/c,d,s*s]
def fit(X,y):
    n=len(X[0]);A=[[sum(r[i]*r[j] for r in X) for j in range(n)]+[sum(r[i]*t for r,t in zip(X,y))] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(A[r][i]));A[i],A[p]=A[p],A[i]
        for r in range(n):
            if r!=i:
                f=A[r][i]/A[i][i];A[r]=[x-f*z for x,z in zip(A[r],A[i])]
    return [A[i][n]/A[i][i] for i in range(n)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
lone=boxes(S+'fn/lone.txt');own=boxes('own.txt');last=boxes(S+'pcw/0247-water/last.txt');mol=boxes('/home/user/phys/runs/e8f/hogg/simulation/trial/pc-water/molecules.txt')
dens={l.split()[0]:float(l.split()[1].split('-')[1]) for l in open(S+'pcw/0247-water/last.conditions') if l.strip()}
for x,d,o2 in(('df1','df1','own-df1'),('optb88','b88','own-b88'),('rev-df2','rev','own-rev')):
    X=[];y=[];O={}
    for f in os.listdir(S+'fn/df2'):
        n=f[:-4]
        if n not in mol and n not in last and n not in lone:continue
        if n in lone and os.path.exists(S+'fn/%s/%s'%(d,f)):
            a,o=rd(S+'fn/df2/'+f);b,_=rd(S+'fn/%s/%s'%(d,f));X.append(feat(lone[n][1]));y.append((b-a-o[x])*K)
    for n in own:
        a,o=rd('own-df2/%s.txt'%n);b,_=rd('%s/%s.txt'%(o2,n));O[n]=(b-a-o[x])*K;X.append(feat(own[n][1]));y.append(O[n])
    c=fit(X,y);print(x,'alone: mean %.3f sd %.3f, fit off by %.4f'%(st.mean(y),st.pstdev(y),st.pstdev([dot(c,r)-t for r,t in zip(X,y)])))
    dl=[]
    for b in('l04','l08','l12','l18','l22','l26'):
        p='02493-others-check-%s/%s.txt'%(x,b)
        if not os.path.exists(p):continue
        a,o=rd('said/%s.txt'%b);e,_=rd(p);own8=sum(O['%s_%d'%(b,i)] for i in range(8))
        v=((e-a-o[x])*K-own8)/8;dl.append(v/dens[b]);print('   %s %.3f g/cm3: between, solved less asked %+.4f; its molecules alone mean %.3f'%(b,dens[b],v,own8/8))
    if len(dl)<6:continue
    s=st.mean(dl);print('  = %.4f +- %.4f by the density'%(s,st.stdev(dl)/6**.5))
    D='said-'+x;shutil.rmtree(D,ignore_errors=True);shutil.copytree('said',D)
    for f in os.listdir(D):
        n=f[:-4]
        if n not in mol and n not in last and n not in lone:continue
        if n in mol:t=dot(c,feat(mol[n][1]))
        else:
            e,at=last[n];t=sum(dot(c,feat(at[3*i:3*i+3],e)) for i in range(len(at)//3))+s*dens[n]*len(at)/3
        q=open(D+'/'+f).read();q=re.sub(r'(other %s )(\S+)'%re.escape(x),lambda m:m.group(1)+'%.12f'%(float(m.group(2))+t/K),q);open(D+'/'+f,'w').write(q)
