# `count.py` on made-up results whose answer is known: every functional is made to hold each group by the reference and a known share of its own.
# The ledger must give back the counts times that share. `count_test.py`; with BREAK=1 a kind is left out of the counting, with OLD=1 the near pairs' offset is taken off all, and it must say so.
import os,sys,tempfile,random,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import count
from choose import F,EDGE,wider;K=627.509474
R=random.Random(3);w=tempfile.mkdtemp();m=count.counts('water');share={k:[.01*(j+1)*(1 if k[0]=='p' else .3) for j in range(7)] for k in count.KINDS};step=-.02;FULL=1
# The first trial's own are left out here: only what is made up is counted.
count.off_all=count.off
def only(name,where):
    o=os.getcwd();os.chdir(where)
    try:return count.off_all(name,where)
    finally:os.chdir(o)
count.off=only
r4,_,_=wider('water')
def parts(n):return [''.join(str(i) for i in range(n) if p>>i&1) for p in range(2**n-1,0,-1)]
def write(d,i,f):
    os.makedirs(w+'/water-'+d,exist_ok=True);n=2 if i[0]=='p' else 3
    open(w+'/water-%s/%s.txt'%(d,i),'w').write('group\n'+''.join('part %s converged true %s\n'%(p,f(len(p)==n)) for p in parts(n)))
for k in count.KINDS:
    fault={'p0':.02,'p1':.01,'p2':.002,'p3':0.}.get(k,0.) if FULL else 0
    for q in range(12):
        i='%s%02d'%(k,q);h,c2,c3=[R.gauss(0,1)/K for _ in range(3)];pair=k[0]=='p';ref=h+((27*c3-8*c2)/19+r4*(c3-c2) if pair else c2)
        write('top2',i,lambda whole:'hf %.12f mp2 %.12f'%((h,c2) if whole else (0,0)));
        if pair:write('top3',i,lambda whole:'hf %.12f mp2 %.12f'%((h,c3) if whole else (0,0)))
        write('few',i,lambda whole:'hf %.12f mp2 %.12f ccsd %.12f triples %.12f'%((h,c2,c2+(step+fault)/K,0) if whole else (0,)*4))
        if pair:write('few3',i,lambda whole:'hf %.12f mp2 %.12f ccsd %.12f triples %.12f'%((h,c3,c3+(step+fault+.003)/K,0) if whole else (0,)*4))
        if FULL and q<3:write('full',i,lambda whole:'hf %.12f mp2 %.12f ccsd %.12f triples %.12f'%((h,c2,c2+step/K,0) if whole else (0,)*4))
        write('partners',i,lambda whole:' '.join('%s %.12f'%(f,ref+x/K if whole else 0) for f,x in zip(F,share[k])))
if os.environ.get('BREAK'):count.KINDS.remove('t3')
D,C,rows,done,*_,O=count.ledger('water',w);a,b=EDGE['water'];t=b**-3/(a**-3-b**-3);assert abs(np.mean(O['p0'])-.02)<1e-6
want=sum(m[k]*(np.array(share[k])-step)*(1+(t if k=='p3' else 0)) for k in m)
print('found',np.round(D,5));print('wanted',np.round(want,5));assert abs(D-want).max()<1e-5 and abs(C).max()<1e-12;print('right')
up=count.larger('water',w);assert sorted(up)==['p0','p1','p2','p3'] and all(abs(x-(.004 if os.environ.get('BREAK3') else .003))<1e-6 for v in up.values() for x in v);print('right')
