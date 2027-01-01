# The job lists: `jobs.py SHARES NAME:ATOMS..` -> shares/N.jobs, a line a job: name, atoms, what, group. `hold`: the seven functionals, and Hartree-Fock
# and MP2 (top2; pairs top3 as well). `few`: coupled clusters among the empty orbitals MP2 uses. Dealt out in turn, so that every share has some of every kind
# and what is done at any time is spread over all of them.
import sys,os
H=os.path.dirname(os.path.abspath(__file__));n=int(sys.argv[1]);jobs=[]
FEW={'p0':1,'p1':1,'p2':2,'p3':2,'t0':2,'t1':1,'t2':3,'t3':3}   # one of so many by coupled clusters
SECONDS={'p':(134,60),'t':(414,400)}                            # water's, measured (the last: about)
for w in sys.argv[2:]:
    name,each=w.split(':')
    for f in('pairs','threes'):
        ids=[l.split()[1] for l in open('%s/%s-%s.txt'%(H,name,f)) if l.startswith('box')]
        for i in ids:
            k,q=i[:2],int(i[2:]);many=sum(j[:2]==k for j in ids);a,b=SECONDS[i[0]];s=(int(each)/3)**2.3
            jobs.append(((q*0.61803)%1,name,each,'hold',i,a*s))
            if q%FEW[k]==0:jobs.append(((q*0.61803)%1+.02,name,each,'few',i,b*s))
# Coupled clusters among all empty orbitals, of water's threes: what `few` is off by. Ammonia's want 16 GB.
FULL=['t000','t200','t213','t226','t304','t308'] if any(w.startswith('water:') for w in sys.argv[2:]) else []
jobs+=[(.1+.001*q,'water','3','full',i,4600) for q,i in enumerate(FULL)]
jobs.sort();os.makedirs(H+'/shares',exist_ok=True);load=[0]*n;out=[[] for _ in range(n)]
for _,name,each,what,i,s in jobs:
    k=load.index(min(load));load[k]+=s;out[k].append('%s %s %s %s'%(name,each,what,i))
for k in range(n):open('%s/shares/%d.jobs'%(H,k+1),'w').write('\n'.join(out[k])+'\n')
print(len(jobs),'jobs; hours a share:',' '.join('%.1f'%(x/3600) for x in load))
