# The same groups by an outside program (PySCF 2.15) in published function sets: `outside.py GROUPS.txt ATOMS BASIS mp2|cc ID..`.
# For judging the engine's reference only. hf, mp2 (, ccsd, ccsd(t)) of the group beyond its parts, counterpoise, kcal/mol.
import sys,itertools,time
from pyscf import gto,scf,mp,cc
from pyscf.scf import addons
K=627.509474;sym={1:'H',6:'C',7:'N',8:'O'}
f,each,basis,up=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4]
L=open(f).read().split('\n');i=0
while i<len(L):
    w=L[i].split()
    if not w:i+=1;continue
    n=int(w[3]);at=[x.split() for x in L[i+1:i+1+n]];i+=n+1
    if not any(w[1].startswith(p) for p in sys.argv[5:]):continue
    t=time.time();m=n//each;tot=None
    for k in range(1,m+1):
        for c in itertools.combinations(range(m),k):
            a=[[(('' if j//each in c else 'ghost-')+sym[int(x[0])]),[float(y) for y in x[1:]]] for j,x in enumerate(at)]
            g=gto.M(atom=a,basis=basis,unit='B',verbose=0,max_memory=9000);h=scf.RHF(g).density_fit();h.conv_tol=1e-9;h.kernel()
            fc=sum(1 for j,x in enumerate(at) if j//each in c and x[0]!='1')
            if up=='cc':
                q=cc.CCSD(h,frozen=fc).density_fit();q.kernel();e=[h.e_tot,h.e_tot+q.emp2,q.e_tot,q.e_tot+q.ccsd_t()]
            else:
                q=mp.dfmp2.DFMP2(h,frozen=fc);q.kernel();e=[h.e_tot,q.e_tot]
            s=(-1)**(m-k);tot=[s*x+(tot[j] if tot else 0) for j,x in enumerate(e)]
    print(w[1],basis,' '.join('%.4f'%(x*K) for x in tot),'%d functions %.0f s'%(g.nao,time.time()-t),flush=True)
