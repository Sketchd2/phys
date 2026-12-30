import re,math
R=.0019872041;d={}
for l in open('ice64.txt'):
    m=re.search(r'T (\d+) V (\S+) still (\S+) waves (\S+) beyond (\S+) \+- (\S+)',l)
    if m:
        T,V,e,w,b,x=map(float,m.groups());d.setdefault(T,[]).append((V,e+w+b))
g={}
for T,p in d.items():
    (x0,y0),(x1,y1),(x2,y2)=sorted(p);d0,d2=(y0-y1)/(x0-x1),(y2-y1)/(x2-x1);c=(d2-d0)/(x2-x0);x=.5*(x0+x1)-.5*d0/c
    g[T]=y1+(x-x1)*(d0+c*(x-x0))-R*T*math.log(1.5);print('ice',T,'%.4f at %.4f g/cm3'%(g[T],18.015268/6.02214076e23/(x*1.4818471e-25)))
def ice(T):
    t=sorted(g);y=[g[k] for k in t]
    return sum(y[i]*math.prod((T-t[j])/(t[i]-t[j]) for j in range(3) if j!=i) for i in range(3))
SIZE=-.007-.0 # to a box without end, from 64
for f in('mu-all','mu-a','mu-b'):
    mu={float(l.split()[0]):float(l.split()[1]) for l in open(f+'.txt')}
    D={T:mu[T]-.201-ice(T) for T in mu};print(f,{int(T):round(v,3) for T,v in D.items()})
    for name,sh in(('small network',0),('and the box, -0.02',.02),('electrons, ice held 0.15 more',.17),('0.20',.22)):
        t=sorted(D);z=[a+(b-a)*(D[a]+sh)/(D[a]-D[b]) for a,b in zip(t,t[1:]) if (D[a]+sh)*(D[b]+sh)<0];print('  ',name,z)
