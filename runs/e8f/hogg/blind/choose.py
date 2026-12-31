# The rule of `blind-match.md` carried out: what each functional has too strong or too weak between molecules by the reference, and the
# choice that follows. Knows nothing measured. `choose.py water|ammonia`
import sys,os,glob,math,statistics as st
from read import group,beyond
K=627.509474
F=['pbe-df1','df1','cx','df2','rev-df2','optb88','optb86b']
# Ours, not measured: each functional's boiling point at 1 atm by its own boxes and vdW-DF2's heat of boiling, cheaper.md; and what a finer basis takes off.
OURS={'water':(dict(zip(F,[499,365.5,390.9,391.9,390.9,427.1,421.7])),10.03,2.3),'ammonia':(dict(zip(F,[395,272.9,271.5,268.3,249.5,298.0,297.2])),5.99,3.2)}
EDGE={'water':(6.0,8.0),'ammonia':(6.4,8.4)}
# `boxes.py`: each functional less vdW-DF2 between molecules, of the same boxes whole.
WHOLE={'water':[-2.579,.804,.089,0,.252,-.678,-.592],'ammonia':[-2.814,.238,.130,0,.592,-.596,-.545]}
def partners(f):
    e={}
    for l in open(f):
        w=l.split()
        if w[0]=='part':
            assert w[3]=='true',f;e[w[1]]=[float(w[w.index(x)+1]) for x in F]
    return beyond(e,max(e,key=len))
def reference(name,i):
    a=group('results/%s-top2/%s.txt'%(name,i));w=max(a,key=len);a=beyond(a,w);p='results/%s-top3/%s.txt'%(name,i)
    if not os.path.exists(p):return a[1],a[0],a[1]-a[0]
    b=beyond(group(p),w);c2,c3=a[1]-a[0],b[1]-b[0]
    return b[0]+(27*c3-8*c2)/19,b[0],c3
def wider(name):
    # How far the end of the ladder lies past what the first two rungs foretell, as a share of the step between them, from the pairs
    # that were also done with the third: (what 3 and 4 foretell) less (what 2 and 3 do), over (3 less 2). And its scatter.
    x=[];y=[]
    for p in sorted(glob.glob('results/%s-top4/p*.txt'%name)):
        i=os.path.basename(p)[:-4]
        if not os.path.exists('results/%s-top3/%s.txt'%(name,i)):continue
        a,b,c=[beyond(group('results/%s-top%d/%s.txt'%(name,t,i)),'01') for t in(2,3,4)];c2,c3,c4=[v[1]-v[0] for v in(a,b,c)]
        x.append(c3-c2);y.append(c[0]+(64*c4-27*c3)/37-b[0]-(27*c3-8*c2)/19)
    if not x:return 0,0,0
    r=sum(a*b for a,b in zip(x,y))/sum(a*a for a in x);return r,(sum((b-r*a)**2 for a,b in zip(x,y))/sum(a*a for a in x)/max(1,len(x)-1))**.5*1,len(x)
def step(name,i):
    p='results/%s-top3/%s.txt'%(name,i)
    if not os.path.exists(p):return 0
    a,b=beyond(group('results/%s-top2/%s.txt'%(name,i)),'01'),beyond(group(p),'01');return b[1]-b[0]-a[1]+a[0]
def ids(name,k):return sorted(os.path.basename(p)[:-4] for p in glob.glob('results/%s-partners/%s*.txt'%(name,k)) if os.path.exists('results/%s-top3/%s'%(name,os.path.basename(p))) or k[0]=='t')
def coupled(name):
    # CCSD(T) less MP2 of the pairs asked, by shell.
    d={}
    for p in glob.glob('results/%s-cc/p*.txt'%name):
        e=group(p);v=beyond(e,'01');d.setdefault(os.path.basename(p)[1],[]).append(v[3]-v[1])
    return d
def main(name):
    counts=[l.split() for l in open('counts.txt') if l.startswith(name)]
    many=[float(c[-1]) for c in counts[:4]]+[float(counts[4][5]),float(counts[4][7])]+[float(c.split()[-1]) for c in open('farther-counts.txt') if c.startswith(name)]
    cc=coupled(name);r4,e4,n4=wider(name);W=0;Y=[0]*7;D=[0]*7;V=[0]*7;R=0;S=[];per={}
    print(name,'  kcal/mol a molecule, functional less reference (more is weaker)\n%-22s%4s'%('','n'),''.join('%9s'%f for f in F),'   reference')
    for k,m in zip(['p0','p1','p2','p3','t0','t1','t2'],many):
        I=ids(name,k)
        if not I:continue
        ref=[reference(name,i)[0] for i in I];c=cc.get(k[1],[0]) if k[0]=='p' else [0];ref=[r+st.mean(c)+r4*step(name,i) for i,r in zip(I,ref)];W+=m*st.mean([step(name,i) for i in I])
        fs=[partners('results/%s-partners/%s.txt'%(name,i)) for i in I];per[k]=(I,ref,fs)
        row=[]
        for j in range(7):
            d=[f[j]-r for f,r in zip(fs,ref)];x=m*st.mean(d);D[j]+=x;e=m*st.stdev(d)/len(d)**.5 if len(d)>1 else abs(x);V[j]+=e*e;row.append(x);g=[f[j]-f[3] for f in fs];Y[j]+=m*m*st.variance(g)/len(g) if len(g)>1 else 0
        R+=m*st.mean(ref);S.append([[m*(f[j]-r) for j in range(7)] for f,r in zip(fs,ref)])
        print('%-22s%4d'%('%s, %.2f a molecule'%(k,m),len(I)),''.join('%9.3f'%x for x in row),'%9.3f'%(m*st.mean(ref)),'  CCSD(T) less MP2 %+.3f of %d'%(m*st.mean(c),len(c)) if c!=[0] else '')
    if 'p3' in per:
        # Beyond the last shell, falling as the sixth power of the distance from what the last shell shows.
        a,b=EDGE[name];t=b**-3/(a**-3-b**-3);x=[t*many[3]*st.mean([f[j]-r for f,r in zip(per['p3'][2],per['p3'][1])]) for j in range(7)]
        D=[d+y for d,y in zip(D,x)];print('%-26s'%'farther, by r^-6',''.join('%9.3f'%y for y in x))
    print('the third rung moves the reference by %+.3f +- %.3f, of %d pairs (inside the numbers)'%(r4*W,abs(e4*W),n4))
    print('%-26s'%'all',''.join('%9.3f'%x for x in D),'%9.3f'%R);print('%-26s'%'  its error',''.join('%9.3f'%v**.5 for v in V))
    k=F.index('df2');print('%-26s'%'less vdW-DF2: groups say',''.join('%9.3f'%(d-D[k]) for d in D));print('%-26s'%'  the whole boxes say',''.join('%9.3f'%x for x in WHOLE[name]));print('%-26s'%'  the draw errs by',''.join('%9.3f'%y**.5 for y in Y))
    T,H,fine=OURS[name];s=H/T['df2'];print('%-26s'%'boils, by its own boxes',''.join('%9.1f'%T[f] for f in F))
    fore=[T[f]-fine+d/s for f,d in zip(F,D)];print('%-26s'%'  and put right',''.join('%9.1f'%t for t in fore),'  %.1f +- %.1f among all but the first'%(st.mean(fore[1:]),st.stdev(fore[1:])))
    o=sorted(range(7),key=lambda j:abs(D[j]));tied=[F[j] for j in o if abs(D[j])<=abs(D[o[0]])+V[o[0]]**.5]
    print('chosen alone:',F[o[0]],'%+.3f'%D[o[0]],'; tied within its error:',', '.join(tied))
    best=[]
    for a in range(7):
        for b in range(a):
            if D[a]*D[b]<0:
                w=D[b]/(D[b]-D[a]);v=sum(st.variance([w*r[a]+(1-w)*r[b] for r in s])/len(s) for s in S if len(s)>1);best.append((v**.5,F[a],w,F[b],1-w))
    for v,a,w,b,u in sorted(best)[:4]:print('mixture: %.2f %s + %.2f %s, error %.3f'%(w,a,u,b,v))
    return D,[v**.5 for v in V],fore
if __name__=='__main__':main(sys.argv[1])
