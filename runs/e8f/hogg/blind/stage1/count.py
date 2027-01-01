# Stage 1's ledger by `RULE.md`. Nothing measured is in it. `count.py NAME [RESULTS]`
import sys,os,glob,numpy as np
H=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,os.path.join(H,'..'));os.chdir(os.path.join(H,'..'))
from read import group,beyond
from choose import F,OURS,EDGE,partners,wider
KINDS=['p0','p1','p2','p3','t0','t1','t2','t3'];IN=[0,1,2,3,4];RUN=1.5
def held(p):
    e=group(p);return beyond(e,max(e,key=len))
def changed(p):
    v=held(p);return v[3]-v[1]
def near(d):
    # The covariance of a mean, by neighbours in the draw's order.
    d=np.atleast_2d(np.asarray(d,float));n=len(d);s=d[1:]-d[:-1];return s.T@s/(2*(n-1)*n)
def larger(name,where):
    # What more functions change of coupled clusters less MP2, by kind: `fine3`, nearly all orbitals, less `full`. (`OLD=1`: `few3` less `few`, which jumps.)
    got={};big,small=('few3','few') if os.environ.get('OLD') else ('fine3','full')
    for p in sorted(glob.glob('%s/%s-%s/*.txt'%(where,name,big))):
        q=p.replace('-%s/'%big,'-%s/'%small)
        if os.path.exists(q):got.setdefault(os.path.basename(p)[:2],[]).append(changed(p)-changed(q))
    return got
def counts(name):return {l.split()[0]:float(l.split()[1]) for l in open('%s/%s-counts.txt'%(H,name)) if l[0]!='#'}
def off(name,where):
    # What the few empty orbitals are off by, by kind: pairs of this substance and threes of whichever have both. (Until 31 December the near
    # pairs' was taken off every pair: `RULE.md`, "A mistake in the rule". `OLD=1` counts so.)
    got={k:[] for k in KINDS}
    for a,b in(('results/%s-few'%name,'results/%s-cc'%name),('results/water-three-few','results/water-three-cc'),(where+'/water-few',where+'/water-full')):
        for p in glob.glob(a+'/*.txt'):
            q=b+'/'+os.path.basename(p)
            if os.path.exists(q):got[os.path.basename(p)[:2]].append(changed(p)-changed(q))
    if os.environ.get('OLD'):
        for c in 'pt':
            every=sum((got[k] for k in KINDS if k[0]==c),[])
            for k in KINDS:
                if k[0]==c:got[k]=every
        return got
    near3=got['t0']+got['t1']+got['t2']
    for k in('t0','t1','t2'):got[k]=near3
    return got
def ledger(name,where):
    m=counts(name);r4,_,_=wider(name);O=off(name,where);D=np.zeros(7);C=np.zeros((7,7));rows={};more={};done={}
    trip=0;ladder=0;off2=0
    for k in KINDS:
        ids=sorted(os.path.basename(p)[:-4] for p in glob.glob('%s/%s-partners/%s*.txt'%(where,name,k)))
        ids=[i for i in ids if os.path.exists('%s/%s-top2/%s.txt'%(where,name,i)) and (k[0]=='t' or os.path.exists('%s/%s-top3/%s.txt'%(where,name,i)))]
        d=[]
        for i in ids:
            a=held('%s/%s-top2/%s.txt'%(where,name,i));c2=a[1]-a[0];ref=a[1]
            if k[0]=='p':b=held('%s/%s-top3/%s.txt'%(where,name,i));c3=b[1]-b[0];ref=b[0]+(27*c3-8*c2)/19+r4*(c3-c2)
            d.append([x-ref for x in partners('%s/%s-partners/%s.txt'%(where,name,i))])
        cc=[held(p) for p in sorted(glob.glob('%s/%s-few/%s*.txt'%(where,name,k)))];x=[v[3]-v[1] for v in cc];o=np.mean(O[k]) if O[k] else 0
        if len(d)<2:print('  too few of',k);continue
        d=np.array(d);step=np.mean(x)-o if x else 0;D+=m[k]*(d.mean(0)-step);C+=m[k]**2*near(d);rows[k]=m[k]*(d.mean(0)-step);done[k]=(len(d),len(x),m[k]*step)
        if len(x)>1:ladder+=m[k]**2*np.var(x,ddof=1)/len(x)
        if cc:trip+=m[k]*np.mean([v[3]-v[2] for v in cc])
    a,b=EDGE[name];t=b**-3/(a**-3-b**-3);rows['farther']=t*rows['p3'];D+=rows['farther']
    # Its error: each kind's scatter by its number; a kind with fewer than three by the scatter pooled over its sort. What comes of p3 comes again farther out.
    for c in 'pt':
        ks=[k for k in KINDS if k[0]==c and O[k]];seen=set();q=f=0
        for k in ks:
            if id(O[k]) in seen:continue
            seen.add(id(O[k]));q+=((np.array(O[k])-np.mean(O[k]))**2).sum();f+=len(O[k])-1
        for g in seen:
            v=next(O[k] for k in ks if id(O[k])==g);many=sum(m[k]*(1+(t if k=='p3' else 0)) for k in ks if id(O[k])==g)
            if f:off2+=many**2*(np.var(v,ddof=1) if len(v)>2 else q/f)/len(v)
    few=off2**.5
    return D,C,rows,done,ladder**.5,few,abs(trip)/3,O
def together(D,C,T,s):
    C=C[np.ix_(IN,IN)]/s**2+RUN**2*np.eye(len(IN));w=np.linalg.solve(C,np.ones(len(IN)));w/=w.sum();t=T[IN]+D[IN]/s;return w,t,w@t,(w@C@w)**.5
def main(name,where=None):
    where=where or H+'/results';D,C,rows,done,ladder,few,past,O=ledger(name,where)
    m=counts(name);up=larger(name,where)
    import io,contextlib,lone_count
    with contextlib.redirect_stdout(io.StringIO()):L=np.array(lone_count.main(name))
    lone={'water':(.016,.04/3),'ammonia':(.12,.03/3)}[name]   # `lone-count-NAME.txt`: its error, and a third of MP2's last step
    T,B,fine=OURS[name];s=B/T['df2'];own=np.array([T[f]-fine for f in F])
    print(name,'kcal/mol a molecule, functional less reference (more: it holds too weakly)');print('%-10s%5s%5s'%('','n','cc'),''.join('%9s'%f for f in F),'   coupled clusters')
    for k in rows:print('%-10s%5s%5s'%(k,*(done[k][:2] if k in done else ('',''))),''.join('%9.3f'%x for x in rows[k]),'%9.3f'%done[k][2] if k in done else '')
    print('%-20s'%'itself',''.join('%9.3f'%x for x in L));D=D+L;print('%-20s'%'all',''.join('%9.3f'%x for x in D));print('%-20s'%'the draw',''.join('%9.3f'%x for x in np.sqrt(np.diag(C))))
    w,t,got,e=together(D,C,own,s);print('boils, own boxes    ',''.join('%9.1f'%x for x in own));print('put right           ',''.join('%9.1f'%x for x in own+D/s));print('weights             ',''.join('%9.2f'%x for x in w))
    parts={'the draw and the runs':e,'coupled clusters\' mean':ladder/s,'what few are off by':few/s,'functions too few for them':abs(sum(m[k]*np.mean(v) for k,v in up.items()))/s,'past CCSD(T), a guess':past/s,'the molecule itself':np.hypot(*lone)/s}
    for k,v in parts.items():print('  %-26s%6.1f K'%(k,v))
    print('few less full:',' | '.join(k+' '+' '.join('%+.4f'%x for x in O[k]) for k in KINDS if O[k]))
    print('top3 less top2:',' '.join('%s %s'%(k,' '.join('%+.4f'%x for x in v)) for k,v in up.items()))
    d=C[np.ix_(IN,IN)]/s**2+RUN**2*np.eye(len(IN));r=t-got;P=np.eye(len(IN))-np.outer(np.ones(len(IN)),w);expect=np.trace(P@d@P.T)
    print('the five scatter by %.1f K where the draw says %.1f'%((r@r/len(IN))**.5,(expect/len(IN))**.5));print('FORETOLD %.1f +- %.1f K at 1 atm'%(got,sum(v*v for v in parts.values())**.5))
    return got
if __name__=='__main__':main(*sys.argv[1:])
