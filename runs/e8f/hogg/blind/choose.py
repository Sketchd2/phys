# The rule of `blind-match.md` carried out: what each functional has too strong or too weak between molecules by the reference, and the
# choice that follows. Knows nothing measured. `choose.py water|ammonia`
import sys,os,glob,math,statistics as st
from read import group,beyond
K=627.509474
F=['pbe-df1','df1','cx','df2','rev-df2','optb88','optb86b']
# Ours, not measured: each functional's boiling point at 1 atm by its own boxes and vdW-DF2's heat of boiling, cheaper.md; and what a finer basis takes off.
OURS={'water':(dict(zip(F,[499,365.5,390.9,391.9,390.9,427.1,421.7])),10.03,2.3),'ammonia':(dict(zip(F,[395,272.9,271.5,268.3,249.5,298.0,297.2])),5.99,3.2)}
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
def ids(name,k):return sorted(os.path.basename(p)[:-4] for p in glob.glob('results/%s-partners/%s*.txt'%(name,k)) if os.path.exists('results/%s-top3/%s'%(name,os.path.basename(p))) or k[0]=='t')
def coupled(name):
    # CCSD(T) less MP2 of the pairs asked, by shell.
    d={}
    for p in glob.glob('results/%s-cc/p*.txt'%name):
        e=group(p);v=beyond(e,'01');d.setdefault(os.path.basename(p)[1],[]).append(v[3]-v[1])
    return d
def main(name):
    counts=[l.split() for l in open('counts.txt') if l.startswith(name)]
    many=[float(c[-1]) for c in counts[:4]]+[float(counts[4][5]),float(counts[4][7])]
    cc=coupled(name);D=[0]*7;V=[0]*7;R=0;S=[];per={}
    print(name,'  kcal/mol a molecule, functional less reference (more is weaker)\n%-22s%4s'%('','n'),''.join('%9s'%f for f in F),'   reference')
    for k,m in zip(['p0','p1','p2','p3','t0','t1'],many):
        I=ids(name,k)
        if not I:continue
        ref=[reference(name,i)[0] for i in I];c=cc.get(k[1],[0]) if k[0]=='p' else [0];ref=[r+st.mean(c) for r in ref]
        fs=[partners('results/%s-partners/%s.txt'%(name,i)) for i in I];per[k]=(I,ref,fs)
        row=[]
        for j in range(7):
            d=[f[j]-r for f,r in zip(fs,ref)];x=m*st.mean(d);D[j]+=x;e=m*st.stdev(d)/len(d)**.5 if len(d)>1 else abs(x);V[j]+=e*e;row.append(x)
        R+=m*st.mean(ref);S.append([[m*(f[j]-r) for j in range(7)] for f,r in zip(fs,ref)])
        print('%-22s%4d'%('%s, %.2f a molecule'%(k,m),len(I)),''.join('%9.3f'%x for x in row),'%9.3f'%(m*st.mean(ref)),'  CCSD(T) less MP2 %+.3f of %d'%(m*st.mean(c),len(c)) if c!=[0] else '')
    print('%-26s'%'all',''.join('%9.3f'%x for x in D),'%9.3f'%R);print('%-26s'%'  its error',''.join('%9.3f'%v**.5 for v in V))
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
if __name__=='__main__':main(sys.argv[1])
