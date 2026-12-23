"""Stored surface: the energy as a sum over atoms of a smooth function of the
arrangement around each (within RC), found by regularised least squares on
energies and forces (sparse Gaussian-process regression over a density power
spectrum). No interaction form is assumed. Optionally the long-range Coulomb
energy of the lone molecule's own charges is taken out first ("lr")."""
import sys,time,numpy as np,jax,jax.numpy as jnp
from truth import *
RC=float(__import__("os").environ.get("RC","5.0")); NR=int(__import__("os").environ.get("NR","7")); ZETA=int(__import__("os").environ.get("ZETA","3")); WF=float(__import__("os").environ.get("WF","0.9"))
CEN=jnp.linspace(0.9,RC-0.4,NR); WID=(RC-1.3)/(NR-1)*WF
def ylm(u):
    x,y,z=u[...,0],u[...,1],u[...,2]; s=jnp.sqrt
    return [jnp.ones(x.shape+(1,)), s(3.)*u, jnp.stack([s(15.)*x*y,s(15.)*y*z,s(5.)/2*(3*z*z-1),s(15.)*x*z,s(15.)/2*(x*x-y*y)],-1),
      jnp.stack([s(35/8.)*y*(3*x*x-y*y),s(105.)*x*y*z,s(21/8.)*y*(5*z*z-1),s(7.)/2*z*(5*z*z-3),s(21/8.)*x*(5*z*z-1),s(105.)/2*z*(x*x-y*y),s(35/8.)*x*(x*x-3*y*y)],-1)]
IU=np.triu_indices(2*NR)
def describe(nw,L):
    n=3*nw; t=np.arange(-1,2) if RC>L/2 else np.arange(0,1); T=jnp.array(np.array(np.meshgrid(t,t,t)).reshape(3,-1).T*L)
    o=np.arange(n)%3==0; sp=jnp.array(np.stack([o,~o],1)*1.0)
    zero=(jnp.abs(T).sum(1)==0)[None,None]&(jnp.eye(n)>0)[...,None]
    def f(R):
        d=R[None]-R[:,None]; d=(d-L*jnp.round(d/L))[:,:,None]+T
        r2=(d**2).sum(-1); on=(r2<RC*RC)&~zero; r=jnp.sqrt(jnp.where(on,r2,1.0)); u=d/r[...,None]
        fc=jnp.where(on,0.5*(1+jnp.cos(jnp.pi*r/RC)),0.0)
        g=jnp.exp(-0.5*((r[...,None]-CEN)/WID)**2)*fc[...,None]*(2.0/ (1+r[...,None]))
        out=[]
        for l,Y in enumerate(ylm(u)):
            c=jnp.einsum("ijtr,ijtm,js->isrm",g,Y,sp).reshape(n,2*NR,-1)
            p=jnp.einsum("iam,ibm->iab",c,c)/np.sqrt(2*l+1)
            out.append(p[:,IU[0],IU[1]]*np.where(IU[0]==IU[1],1,np.sqrt(2)))
        x=jnp.concatenate(out,1); return x/jnp.linalg.norm(x,axis=1,keepdims=True)
    return f
NP=int(__import__("os").environ.get("NP","0")); RP=float(__import__("os").environ.get("RP","6.0"))
def pairs(nw,L):
    """Sums over pairs of atoms in different molecules (images included) of
    smooth functions of their distance: O-O, O-H and H-H, NP of each."""
    n=3*nw; T=jnp.array(np.array(np.meshgrid(*[np.arange(-1,2)]*3)).reshape(3,-1).T*L); o=np.arange(n)%3==0
    kind=jnp.array(np.stack([np.outer(o,o),np.outer(o,~o)|np.outer(~o,o),np.outer(~o,~o)])*0.5); mol=np.arange(n)//3
    own=jnp.array(mol[:,None]==mol[None])[...,None]&(jnp.abs(T).sum(1)==0); c=jnp.linspace(1.2,RP-0.3,max(NP,2)); w=(RP-1.5)/(max(NP,2)-1)
    def f(R):
        d=R[None]-R[:,None]; k=jnp.round((R[::3][None]-R[::3][:,None])/L); k=jnp.repeat(jnp.repeat(k,3,0),3,1)
        d=(d-L*k)[:,:,None]+T; r2=(d**2).sum(-1); on=(r2<RP*RP)&~own; r=jnp.sqrt(jnp.where(on,r2,1.0)); fc=jnp.where(on,(1-(r/RP)**2)**2,0.0)
        return jnp.einsum("pij,ijtn->pn",kind,jnp.exp(-0.5*((r[...,None]-c)/w)**2)*fc[...,None]).reshape(-1)
    return f
class Surface:
    def __init__(s,mode,M=400): s.mode,s.M=mode,M
    def tools(s,nw,L):
        f=describe(nw,L); base=make(nw,L,fixed=True) if s.mode=="lr" else make(nw,L,alone=True); return f,base
    def fit(s,sets,sE=0.05,sF=0.3,seed=0):
        """sets: (nw,L,R,E,F) lists. sE per molecule kcal/mol, sF kcal/mol/A."""
        rng=np.random.default_rng(seed); pool=[]; 
        for nw,L,R,E,F in sets:
            f,_=s.tools(nw,L); fj=jax.jit(f); pick=rng.permutation(len(R))[:200]
            X=np.concatenate([np.array(fj(jnp.array(R[i]))) for i in pick]); sp=np.tile(np.arange(3*nw)%3>0,len(pick)); pool.append((X,sp))
        X=np.concatenate([p[0] for p in pool]); sp=np.concatenate([p[1] for p in pool]); s.P=[]
        for q in (False,True):
            Xs=X[sp==q]; Xs=Xs[rng.permutation(len(Xs))[:4000]]; k=[0]; d=1-Xs@Xs[0]
            for _ in range(s.M-1): j=int(np.argmax(d)); k.append(j); d=np.minimum(d,1-Xs@Xs[j])
            s.P.append(jnp.array(Xs[k]))
        nb=2*s.M+2+3*NP; A=jnp.zeros((nb,nb)); b=jnp.zeros(nb)
        s.e0=sum(E.sum() for *_,E,F in sets)/sum(len(E)*nw for nw,L,R,E,F in sets) if s.mode!="lr" else None
        for nw,L,R,E,F in sets:
            f,base=s.tools(nw,L); O=np.arange(3*nw)%3==0; n=3*nw
            pf=pairs(nw,L)
            @jax.jit
            def rows(Rc,e,fo):
                eb,gb=jax.value_and_grad(base)(Rc)
                x=f(Rc); J=jax.jacfwd(lambda v:f(v.reshape(-1,3)))(Rc.reshape(-1)) # n,D,3n
                KE_=[];KF=[]
                for P,sel in ((s.P[0],np.where(O)[0]),(s.P[1],np.where(~O)[0])):
                    k=x[sel]@P.T; KE_.append((k**ZETA).sum(0))
                    G=jnp.einsum("iD,iDc->ic",x[sel]*0,J[sel]) if False else None
                    JP=jnp.einsum("iDc,mD->imc",J[sel],P); KF.append(jnp.einsum("im,imc->cm",ZETA*k**(ZETA-1),JP))
                re=jnp.concatenate(KE_+[jnp.array([nw*1.0,2.0*nw*0])]+([pf(Rc)] if NP else []))
                rf=-jnp.concatenate(KF+[jnp.zeros((3*n,2))]+([jax.jacrev(pf)(Rc).reshape(3*NP,-1).T] if NP else []),1)
                we=1/(sE*nw); wf=1/sF; te=(e-eb); tf=(fo+gb).reshape(-1)
                return we**2*jnp.outer(re,re)+wf**2*rf.T@rf, we**2*re*te+wf**2*rf.T@tf
            for i in range(len(R)):
                a_,b_=rows(jnp.array(R[i]),E[i],jnp.array(F[i])); A+=a_; b+=b_
        s.A,s.b=np.array(A),np.array(b); s.solve(); return s
    def solve(s,var=float(__import__('os').environ.get('VAR','100'))):
        reg=np.zeros_like(s.A); M=s.M
        for q in (0,1): K=np.array((s.P[q]@s.P[q].T)**ZETA); reg[q*M:(q+1)*M,q*M:(q+1)*M]=K/var+1e-9*np.eye(M)
        reg[2*M:2*M+2,2*M:2*M+2]=1e-8*np.eye(2); reg[2*M+2:,2*M+2:]=np.eye(3*NP)/float(__import__('os').environ.get('VP','25')); s.w=jnp.array(np.linalg.solve(s.A+reg,s.b))
    def energy(s,nw,L):
        f,base=s.tools(nw,L); O=np.where(np.arange(3*nw)%3==0)[0]; H=np.where(np.arange(3*nw)%3>0)[0]; M=s.M
        pf=pairs(nw,L)
        def e(R):
            x=f(R); return base(R)+((x[O]@s.P[0].T)**ZETA@s.w[:M]).sum()+((x[H]@s.P[1].T)**ZETA@s.w[M:2*M]).sum()+s.w[2*M]*nw+((pf(R)@s.w[2*M+2:]) if NP else 0.0)
        return e
def load(p,k=None):
    d=np.load(p); L=float(d["L"]); R=d["R"]; nw=R.shape[1]//3; i=np.random.default_rng(5).permutation(len(R))[:k]
    return nw,L,R[i],d["E"][i],d["F"][i]
def test(s,data):
    nw,L,R,E,F=data; g=jax.jit(jax.value_and_grad(s.energy(nw,L))); e=[];f=[]
    for i in range(len(R)): a,b=g(jnp.array(R[i])); e.append(float(a));f.append(-np.array(b))
    b0=jax.jit(jax.grad(make(nw,L,alone=True))); F0=np.array([-np.array(b0(jnp.array(x))) for x in R])
    e=np.array(e); f=np.array(f); de=(e-E)/nw
    return de.mean(),de.std(),np.sqrt(((f-F)**2).mean()),np.sqrt(((F-F0)**2).mean())
