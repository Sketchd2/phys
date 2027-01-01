"""Is the pseudo code of `exact-solver.md` right? Not the solver: four electrons among eight spin orbitals, numbers by chance.
First its terms, signs and factors against the whole space by brute force; then its one step on ascending strings against those terms.
`python3 exact-solver-check.py`, seconds; with `count` after it one sign is left out, and the step is wrong."""
import numpy as np, itertools as I
from math import factorial as F
from collections import Counter
O,V=4,4;N=O+V;rng=np.random.default_rng(3)
# --- the whole space, by brute force
Z=np.diag([1.,-1]);A=np.array([[0,1.],[0,0]]);E=np.eye(2)
def kron(l):
    m=np.eye(1)
    for x in l:m=np.kron(m,x)
    return m
a=[kron([Z]*p+[A]+[E]*(N-p-1)) for p in range(N)];c=[x.T for x in a]
def anti(x,axes):
    out=np.zeros_like(x)
    for p in I.permutations(axes):
        s=(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)));o=list(range(x.ndim))
        for q,r in zip(axes,p):o[q]=r
        out+=s*x.transpose(o)
    return out/F(len(axes))
h=rng.normal(size=(N,N));v=anti(anti(rng.normal(size=(N,)*4),(0,1)),(2,3))     # v[pqrs] p+ q+ s r /4; no symmetry else is assumed
t={m:anti(anti(rng.normal(size=(V,)*m+(O,)*m)*.3,tuple(range(m))),tuple(range(m,2*m))) for m in range(1,5)}
vac=np.zeros(2**N);vac[0]=1;ref=vac
for i in reversed(range(O)):ref=c[i]@ref
def H(h,v):
    M=sum(h[p,q]*c[p]@a[q] for p in range(N) for q in range(N));cc={(p,q):c[p]@c[q] for p in range(N) for q in range(N)};aa={(r,s):a[s]@a[r] for r in range(N) for s in range(N)}
    for p in range(N):
        for q in range(p):
            M=M+cc[p,q]@sum(v[p,q,r,s]*aa[r,s] for r in range(N) for s in range(r))
    return M
def T(m):
    M=np.zeros((2**N,)*2)
    for vs in I.combinations(range(V),m):
        for os in I.combinations(range(O),m):
            x=np.eye(2**N)
            for b,i in zip(vs,os):x=x@c[O+b]@a[i]
            M+=t[m][vs+os]*x
    return M
def exp(M,x):
    out=x.copy();y=x
    for k in range(1,40):
        y=M@y/k
        if not np.abs(y).any():break
        out=out+y
    return out
def exact(M,Tt,k):
    y=exp(-Tt,M@exp(Tt,ref));out=np.zeros((V,)*k+(O,)*k)
    for vs in I.permutations(range(V),k):
        for os in I.permutations(range(O),k):
            x=ref
            for b,i in zip(vs,os):x=c[O+b]@(a[i]@x)
            out[vs+os]=x@y
    return out
# --- the rule
def terms(k,n,low):
    """Every connected term of <k| H e^T |0>: (body, holes met nh, particles met np, [(m,h,p)..])"""
    for body in(1,2):
        for nh in range(body+1):
            for np_ in range(body+1):
                def go(nh_,np__,last,acc):
                    if nh_==0 and np__==0:
                        if sum(m for m,_,_ in acc)+body-nh-np_==k:yield tuple(acc)
                        return
                    for m in range(low,n+1):
                        for x in range(min(m,nh_)+1):
                            for y in range(min(m,np__)+1):
                                if x+y and (m,x,y)>=last:yield from go(nh_-x,np__-y,(m,x,y),acc+[(m,x,y)])
                for ts in go(nh,np_,(0,0,0),[]):yield body,nh,np_,ts
def value(k,f,v,term):
    body,nh,np_,ts=term;o,w=slice(0,O),slice(O,N)
    # lines: names; operators in order: bra i+ a .. | H p+ r q+ s | T a+ i ..
    fresh=iter('ABCDEFGHJKLMNPQRSTUVWXYZ');hm=[next(fresh) for _ in range(nh)];pm=[next(fresh) for _ in range(np_)]
    ea=list('abcd'[:k]);ei=list('ijkl'[:k]);la,li=iter(ea),iter(ei)
    Hc=hm+[next(la) for _ in range(body-nh)];Ha=pm+[next(li) for _ in range(body-np_)]   # the creators, then the annihilators
    ops=[x for q in range(k) for x in(ei[q],ea[q])]+[x for q in range(body) for x in(Hc[q],Ha[q])];lab=[(Hc,Ha)];hi,pi=iter(hm),iter(pm)
    for m,x,y in ts:
        ps=[next(pi) for _ in range(y)];hs=[next(hi) for _ in range(x)];ps+=[next(la) for _ in range(m-y)];hs+=[next(li) for _ in range(m-x)]
        ops+=[z for q in range(m) for z in(ps[q],hs[q])];lab.append((ps,hs))
    at={}
    for q,x in enumerate(ops):at.setdefault(x,[]).append(q)
    pr=list(at.values());sign=(-1)**sum(x[0]<y[0]<x[1]<y[1] or y[0]<x[0]<y[1]<x[1] for x,y in I.combinations(pr,2))
    by=1
    for _,x,y in ts:by/=F(x)*F(y)
    for q in Counter(ts).values():by/=F(q)
    g=(f if body==1 else v)[tuple([o]*nh+[w]*(body-nh)+[w]*np_+[o]*(body-np_))]
    r=np.einsum(','.join(''.join(p)+''.join(h) for p,h in lab)+'->'+''.join(ea+ei),g,*[t[m] for m,_,_ in ts],optimize=True)
    # one signed copy for each way of dealing the outside lines to the vertices
    def deal(r,groups,base):
        ways=1;q=F(len(sum(groups,[])))
        for s in groups:ways*=F(len(s))
        return anti(r,tuple(range(base,base+k)))*q/ways if k else r
    pa=[[x for x in p if x in ea] for p,_ in lab];pi_=[[x for x in h if x in ei] for _,h in lab]
    return sign*by*deal(deal(r,pa,0),pi_,k)
def fock(h,v):return h+np.einsum('pjqj->pq',v[:,:O,:,:O])
def rule(k,n,h,v,low):
    f=fock(h,v);out=np.zeros((V,)*k+(O,)*k)
    for x in terms(k,n,low):out=out+value(k,f,v,x)
    if k==0:out=out+np.trace((h+f)[:O,:O])/2
    return out
M=H(h,v)
for n in(2,3,4):
    Tt=sum(T(m) for m in range(1,n+1))
    for k in range(0,n+1):
        want=exact(M,Tt,k);print('T1 in the terms  n',n,'k',k,'terms',len(list(terms(k,n,1))),'largest %.2e worst %.1e'%(abs(want).max(),abs(rule(k,n,h,v,1)-want).max()))
# the singles taken into the integrals
X=np.eye(N);X[O:,:O]=-t[1];Y=np.eye(N);Y[O:,:O]=t[1]
hd=X@h@Y;vd=np.einsum('pa,qb,abcd,cr,ds->pqrs',X,X,v,Y,Y,optimize=True)
for n in(2,3,4):
    Tt=sum(T(m) for m in range(1,n+1))
    for k in range(0,n+1):
        want=exact(M,Tt,k);print('T1 in the integrals n',n,'k',k,'terms',len(list(terms(k,n,2))),'worst %.1e'%abs(rule(k,n,hd,vd,2)-want).max())
import sys
WRONG=sys.argv[1:]
S=lambda n,k:list(I.combinations(range(n),k))
def par(l):return (-1)**sum(l[i]>l[j] for i in range(len(l)) for j in range(i+1,len(l)))
def merge(a,b):
    l=a+b
    return (0,()) if len(set(l))<len(l) else (par(l),tuple(sorted(l)))
def count_sign(pe,ie,rh,rp,ch,cp,kp,kh):
    """parity from [W's operators, T's operators] to [met pairs, the product's operators]; only numbers of lines go in"""
    L=lambda s,n:[(s,q) for q in range(n)]
    W=L('pe',pe)+L('ch',ch)+L('rh',rh)+(L('ie',ie)+L('cp',cp)+L('rp',rp))[::-1]
    Tt=L('Cp',cp)+L('kp',kp)+(L('Ch',ch)+L('kh',kh))[::-1]
    to=[x for q in range(ch) for x in(('ch',q),('Ch',q))]+[x for q in range(cp) for x in(('cp',q),('Cp',q))]+L('pe',pe)+L('kp',kp)+L('rh',rh)+(L('ie',ie)+L('kh',kh)+L('rp',rp))[::-1]
    at={x:q for q,x in enumerate(to)}
    return 1 if 'count' in WRONG else par([at[x] for x in W+Tt])
# W: shape (pe,ie,rh,rp) -> {(P,I,Rh,Rp):number}, every string ascending
def vertex(f,v,body,nh,np_):
    sh=(body-nh,body-np_,nh,np_);g=f if body==1 else v;D={}
    for P in S(V,sh[0]):
        for J in S(O,sh[1]):
            for Rh in S(O,nh):
                for Rp in S(V,np_):D[P,J,Rh,Rp]=g[tuple(O+x for x in P)+Rh+J+tuple(O+x for x in Rp)]
    return sh,D
def step(W,m,ch,cp,by=1.):
    (pe,ie,rh,rp),D=W;kp,kh=m-cp,m-ch;s=count_sign(pe,ie,rh-ch,rp-cp,ch,cp,kp,kh)*by;out={}
    for (P,J,Rh,Rp),w in D.items():
        for Ch in I.combinations(Rh,ch):
            rh2=tuple(x for x in Rh if x not in Ch);s1=par(Ch+rh2)
            for Cp in I.combinations(Rp,cp):
                rp2=tuple(x for x in Rp if x not in Cp);s2=s1*par(Cp+rp2)
                for Kp in S(V,kp):
                    a1,TP=merge(Cp,Kp);a2,P2=merge(P,Kp)
                    if a1*a2==0:continue
                    for Kh in S(O,kh):
                        b1,TI=merge(Ch,Kh);b2,I2=merge(J,Kh)
                        if b1*b2==0:continue
                        k=(P2,I2,rh2,rp2);out[k]=out.get(k,0)+s*s2*a1*a2*b1*b2*w*t[m][TP+TI]
    return (pe+kp,ie+kh,rh-ch,rp-cp),out
f=fock(h,v)
print('the step on strings')
for k in range(0,5):
    want=sum((value(k,f,v,x) for x in terms(k,4,2)),np.zeros((V,)*k+(O,)*k));got=np.zeros_like(want)
    for body,nh,np_,ts in terms(k,4,2):
        W=vertex(f,v,body,nh,np_);by=1.
        for q in Counter(ts).values():by/=F(q)
        for m,x,y in ts:W,by=step(W,m,x,y,by),1.
        for (P,J,_,_),w in W[1].items():got[P+J]+=w
    worst=max(abs(got[P+J]-want[P+J]) for P in S(V,k) for J in S(O,k));print('k',k,'worst %.1e'%worst)
