"""A stand-in for the electron solver: a water with instant answers, many-body
and long-ranged, to measure how a stored surface LEARNS. Not a law for the
engine: its numbers are typical of published water models.
Units: A, kcal/mol, e. Atoms O,H,H per molecule."""
import jax, jax.numpy as jnp, numpy as np
from jax.scipy.special import erfc, erf
jax.config.update("jax_enable_x64", True)
KE=332.06371; EPS=0.1554; SIG=3.1655; Q0=0.35; KQ=260.0; ETA=1.1  # 1/A, smeared charges
DOH=116.09; AOH=2.287; ROH=0.96; KTH=75.9; TH0=1.8646
def kvec(L,a):
    kmax=2*a*4.8; n=int(np.ceil(kmax*L/(2*np.pi))); r=np.arange(-n,n+1)
    v=np.array(np.meshgrid(r,r,r,indexing="ij")).reshape(3,-1).T
    v=v[(v[:,0]>0)|((v[:,0]==0)&((v[:,1]>0)|((v[:,1]==0)&(v[:,2]>0))))]
    k=2*np.pi*v/L; k=k[(k**2).sum(1)<kmax**2]
    return jnp.array(k)
def make(nw,L,fixed=False,alone=False,charges=False,respond=False):
    n=3*nw; a=4.5/L; k=kvec(L,a); k2=(k**2).sum(1); pref=2*4*jnp.pi/L**3*jnp.exp(-k2/(4*a*a))/k2
    t=np.arange(-1,2); T=jnp.array(np.array(np.meshgrid(t,t,t)).reshape(3,-1).T*L)
    mol=np.arange(n)//3; same=jnp.array(mol[:,None]==mol[None,:]); q0=jnp.array([-2*Q0,Q0,Q0]*nw)
    C=np.zeros((nw,n)); C[mol,np.arange(n)]=1; C=jnp.array(C); eye=jnp.eye(n)
    # neutral response: charges = q0 + B s, B spans each molecule's two neutral moves
    B=np.zeros((n,2*nw))
    for m in range(nw): B[3*m,2*m]=-1; B[3*m+1,2*m]=1; B[3*m,2*m+1]=-1; B[3*m+2,2*m+1]=1
    B=jnp.array(B)
    def coul(R):
        d=R[:,None]-R[None]; dm=d-L*jnp.round(d/L)
        ph=R@k.T; c,s=jnp.cos(ph),jnp.sin(ph)
        A=(c*pref)@c.T+(s*pref)@s.T-2*a/jnp.sqrt(jnp.pi)*eye-jnp.pi/(a*a*L**3)
        rr=jnp.sqrt(((dm[None]+T[:,None,None])**2).sum(-1)+jnp.where(eye>0,1e-8,0)[None])
        origin=(jnp.abs(T).sum(1)==0)[:,None,None]
        drop=origin&(eye>0)[None]
        rs=jnp.where(drop,1.0,rr)
        f=jnp.where(drop,0.0,(erfc(a*rs)-erfc(ETA*rs))/rs)
        A=A+f.sum(0)
        # own molecule's charges do not meet (its atoms are bound by the bonds)
        ri=jnp.sqrt((d**2).sum(-1)+eye); inn=same&(eye==0)
        return A-jnp.where(inn,erf(ETA*ri)/ri,0.0)
    def bonded(R):
        X=R.reshape(nw,3,3); u,v=X[:,1]-X[:,0],X[:,2]-X[:,0]
        ru,rv=jnp.linalg.norm(u,axis=1),jnp.linalg.norm(v,axis=1)
        def mo(r): x=AOH*(r-ROH); return DOH*(x**2-x**3+7/12*x**4)
        th=jnp.arccos((u*v).sum(1)/ru/rv)
        return (mo(ru)+mo(rv)).sum()+0.5*KTH*((th-TH0)**2).sum()
    def lj(R):
        O=R[::3]; d=O[:,None]-O[None]; d=d-L*jnp.round(d/L)
        r2=((d[None]+T[:,None,None])**2).sum(-1); self0=(jnp.abs(T).sum(1)==0)[:,None,None]&(jnp.eye(nw)>0)[None]
        r2=jnp.where(self0,1.0,r2); rc=9.0
        sw=jnp.where(r2<rc**2,(1-r2/rc**2)**2,0.0)
        s6=(SIG**2/r2)**3
        return 2*EPS*jnp.where(self0,0.0,4*0.25*4*(s6**2-s6)*sw).sum()/2
    def energy(R):
        if alone: return bonded(R)   # each molecule by itself, no neighbours
        A=KE*coul(R); g=A@q0
        if charges: return 0.5*q0@g
        if fixed: return 0.5*q0@g+bonded(R)+lj(R)
        M=B.T@(A+KQ*eye)@B; b=B.T@g
        s=-jnp.linalg.solve(M,b)
        if respond: return 0.5*q0@g+0.5*b@s
        return 0.5*q0@g+0.5*b@s+bonded(R)+lj(R)
    return energy
def start(side,L,rng):
    w=np.array([[0,0,0],[0.757,0.586,0],[-0.757,0.586,0]])*0.957/0.9573; out=[]
    for i in range(side):
        for j in range(side):
            for k in range(side):
                q=rng.normal(size=4); q/=np.linalg.norm(q); a,b,c,d=q
                M=np.array([[1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)]])
                out.append(w@M.T+(np.array([i,j,k])+0.5)*L/side)
    return np.concatenate(out)
MASS=np.array([15.999,1.008,1.008]); KB=0.0019872041; ACC=4.184e-4  # A/fs^2 per kcal/mol/A/amu
def runner(energy,nw,dt=0.5,gamma=0.01):
    m=jnp.array(np.tile(MASS,nw))[:,None]; g=jax.grad(energy); c=jnp.exp(-gamma*dt)
    def step(st,key,kT):
        R,V,F=st; V=V+0.5*dt*F/m*ACC; R=R+0.5*dt*V
        V=c*V+jnp.sqrt((1-c*c)*kT*ACC/m)*jax.random.normal(key,V.shape); R=R+0.5*dt*V
        F=-g(R); V=V+0.5*dt*F/m*ACC; return (R,V,F)
    @jax.jit
    def run(st,key,kT,E=None):
        def f(s,k): return step(s,k,kT),None
        st,_=jax.lax.scan(f,st,jax.random.split(key,100)); return st
    return run,g
L0=203**(1/3)*0.529177
