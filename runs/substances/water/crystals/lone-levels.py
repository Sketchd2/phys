# a water's true levels at no turning, on its own stored energy, by a sinc grid in two bonds (atom-centred on O) and Legendre points in the angle
import numpy as np,subprocess,sys
NR,NC=int(sys.argv[2]),int(sys.argv[3]); r=np.linspace(1.15,3.1,NR); dr=r[1]-r[0]; c,wc=np.polynomial.legendre.leggauss(NC)
f=lambda v:' '.join('%.12f'%x for x in v)
out=subprocess.run(['./zz_own',sys.argv[1]],input=f(r)+'\n'+f(c)+'\n',capture_output=True,text=True).stdout.split('\n')
m=eval(out[0].split('] [')[0]+']'); V=np.array([float(x) for x in out[1:] if x]).reshape(NR,NR,NC); mO,mH=m[0],m[1]; mu=1/(1/mO+1/mH)
# bond-angle coordinates (Sutcliffe-Tennyson, J=0): T=-1/2mu(d1^2+d2^2) + 1/2(1/mu r1^2+1/mu r2^2) L^2 - cos/mO d1 d2 - 1/mO[...] for functions with the volume r1 r2 sin taken in
i=np.arange(NR); D2=np.where(i[:,None]==i[None],np.pi**2/3,2*(-1.)**(i[:,None]-i[None])/np.where(i[:,None]==i[None],1,(i[:,None]-i[None])**2))/dr**2   # -d2
D1=np.where(i[:,None]==i[None],0,(-1.)**(i[:,None]-i[None])/np.where(i[:,None]==i[None],1,(i[:,None]-i[None])))/dr  # d
P=np.polynomial.legendre.legvander(c,NC-1)*np.sqrt((2*np.arange(NC)+1)/2)*np.sqrt(wc)[:,None]  # point by l
l=np.arange(NC); L2=P@np.diag(l*(l+1.))@P.T; C=np.diag(c)
# derivative of sin*d/dtheta kind: S = sin(theta) d/dtheta = -(1-c^2)d/dc in the Legendre basis
dc=np.zeros((NC,NC))
for a in range(NC):
    n=lambda k:np.sqrt((2*k+1)/2)
    # (1-x^2)P_a' = a(a+1)/(2a+1) (P_{a-1}-P_{a+1})
    if a>0: dc[a-1,a]=a*(a+1)/(2*a+1)*n(a)/n(a-1)
    if a+1<NC: dc[a+1,a]=-a*(a+1)/(2*a+1)*n(a)/n(a+1)
S=P@dc@P.T; I=np.eye(NR); J=np.eye(NC); k=np.kron; ri=np.diag(1/r)
# u = r1 r2 psi. Cross terms: -1/mO [ c d1 d2 + ... ] written symmetric: grad1.grad2 for J=0
# p1.p2 = -(grad1.grad2); grad = rhat d_r + thetahat/r d_theta; between: grad1.grad2 = c d1'd2' + (S/r2 d1' + S/r1 d2')... with d'=d-1/r acting on u
H=k(k(D2,I),J)/(2*mu)+k(k(I,D2),J)/(2*mu)+k(k(np.diag(1/r**2),I),L2)/(2*mu)+k(k(I,np.diag(1/r**2)),L2)/(2*mu)
d=D1-ri  # d/dr of psi on u
# angular operators for J=0, functions of theta between r1 and r2: (rhat1.grad2)=c d2 + (1-c^2)/r2 d/dc ; grad1.grad2 psi = d1(c d2 + (1-c^2)/r2 dc) + (1/r1)[(1-c^2) dc (d2)] + 1/(r1 r2)[ angular ]
Q=S  # (1-c^2) d/dc
A=P@np.diag(l*(l+1.))@P.T
ang=-(C@A)   # placeholder, set below
# angular part: grad_1perp . grad_2perp psi(c) = -c(1-c^2)psi'' + (2c^2 ... ) computed as: sum of (delta-r1r1).(delta-r2r2) d/dc[...]
# = (1+c^2) psi' - c(1-c^2) psi''  ; and L2 psi = -(1-c^2)psi''+2c psi'  =>  = c L2 psi + (1-c^2) psi'
ang=C@A+Q
G=k(k(d,d),C)+k(k(d,ri),Q)+k(k(ri,d),Q)+k(k(ri,ri),ang)
T=H-G/mO; T=(T+T.T)/2; T[np.diag_indices_from(T)]+=V.ravel()
keep=V.ravel()<float(sys.argv[4]); T=T[np.ix_(keep,keep)]

E=np.linalg.eigvalsh(T)
E=np.sort(E)[:60]*627.509474; cm=349.7551
print('levels cm-1',np.round((E[:8]-E[0])*cm,1),'zero-point %.4f kcal/mol, %.1f cm-1'%(E[0],E[0]*cm),keep.sum())
R=0.0019872041
for t in(100,200,240,260,280,300,320,392):print(t,'%.5f'%(E[0]-R*t*np.log(np.exp(-(E-E[0])/R/t).sum())))
