# How much three molecules' dispersion (Axilrod and Teller) is worth in the trial's boxes, kcal/mol a molecule: what neither MP2 nor any of
# the functionals has. An estimate only: C9 = 3/4 polarisability x C6, one centre a molecule, undamped. The two numbers a molecule are from
# memory (atomic units; water 9.8 and 45, ammonia 14.4 and 89) and must come from the engine if this is ever used. `triple.py`
import math,itertools
from groups import boxes,molecules,KIND,H,B
K=627.509474
for name,a,c6 in(('water',9.8,45),('ammonia',14.4,89)):
    each,which,edge,_=KIND[name];D=boxes(H+'simulation/trial/pc-%s/last.txt'%name)
    for cut in(6,8,10,12):
        S=[]
        for b in which:
            e,at=D[b];M=[m[0][1:] for m in molecules(e,at,each)];s=0;R=cut/B;n=range(-3,4)
            for p in M:
                q=[v for v in ([m[k]+e*t[k]-p[k] for k in range(3)] for m in M for t in itertools.product(n,repeat=3)) if 1e-6<math.hypot(*v)<R]
                q=[(v,math.hypot(*v)) for v in q]
                for (v,x),(w,y) in itertools.combinations(q,2):
                    z=math.dist(v,w)
                    if z>R:continue
                    A=(x*x+y*y-z*z)/(2*x*y);P=(x*x+z*z-y*y)/(2*x*z);Q=(y*y+z*z-x*x)/(2*y*z);s+=(1+3*A*P*Q)/(x*y*z)**3
            S.append(.75*a*c6*s/3/len(M)*K)
        print(name,'within %d A'%cut,'%.4f'%(sum(S)/4),' '.join('%.4f'%x for x in S),flush=True)
