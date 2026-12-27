"""Teaches the engine's small network from the large ones, on any arrangements (`student.py` for how it is made).
What it is taught, energy, forces and how the energy answers the box's edge: the large networks' mean, and the charges' whole pull less its smooth far part (`engine.py`), which the engine adds back.
    teach.py NET,NET.. LONE_RESULTS OUT FRAMES..          FRAMES: files of `box ID EDGE ATOMS` (a tenth kept back), or draw.py's directories
env: WIDTH (A), PASSES, START=OUT.npz to go on from, BATCH, and student.py's HID NMAX MIX RC. Writes OUT.npz and OUT.surface."""
import sys,os,time,glob; from engine import *; import student as ST; from ring import Net,EV
import torch; torch.set_num_threads(int(os.environ.get("THREADS","2"))); jax.config.update("jax_enable_x64",True)
W=float(os.environ.get("WIDTH","1.6")); PASSES=int(os.environ.get("PASSES","30")); BATCH=int(os.environ.get("BATCH","8")); n0=8
nets=[Net(p) for p in sys.argv[1].split(",")]; fr=[]
for f in sys.argv[4:]:
    if os.path.isdir(f):
        for g in sorted(glob.glob(f+"/c*.npz")): z=np.load(g); fr+=[(float(L),np.array(R,float)) for L,R in zip(z["L"],z["R"])]
    else: fr+=list(boxes(f).values())
def sound(L,x):      # molecules whole, and nobody much inside the walls (`engine.py`): past those the large networks know nothing
    n=len(x); b=np.linalg.norm(x.reshape(-1,3,3)[:,1:]-x.reshape(-1,3,3)[:,:1],axis=-1).max(); d=x[:,None]-x[None]; d-=L*np.round(d/L); r=np.linalg.norm(d,axis=-1); h=np.arange(n)%3>0; m=np.arange(n)//3
    return b<1.45 and (r+9*(m[:,None]==m[None])-np.where(h[:,None]&h[None],1.4,np.where(h[:,None]|h[None],1.2,2.15))).min()>0
all_=len(fr); fr=[(L,x) for L,x in fr if L>0 and sound(L,x)]; print(len(fr),"arrangements of",all_,flush=True)
# The charges' whole pull less its smooth far part, for any edge: what waves are wanted is settled by the widest box of its sort.
KV={}
def near(L,x):
    n,w=len(x),float(np.ceil(L/4)*4); k=(n,w)
    if k not in KV:
        q=jnp.array([-2*Q0,Q0,Q0]*(n//3)); m=np.arange(n)//3; same=jnp.array(m[:,None]==m[None]); eye=jnp.eye(n); K1=jnp.array(np.array(truth.kvec(1.0,4.5))); T=jnp.array(np.array(np.meshgrid(*[np.arange(-1,2)]*3)).reshape(3,-1).T*1.0); org=(jnp.abs(T).sum(1)==0)[:,None,None]
        N=int(6.44/W*w/(2*np.pi))+1; r=np.arange(-N,N+1); v=np.array(np.meshgrid(r,r,r,indexing="ij")).reshape(3,-1).T; v=v[(v[:,0]>0)|((v[:,0]==0)&((v[:,1]>0)|((v[:,1]==0)&(v[:,2]>0))))]; v=jnp.array(2*np.pi*v[(v**2).sum(1)<=N*N])
        def f(R,L):
            a=4.5/L; k2=(K1**2).sum(1); p=R@(K1.T/L); d=R[:,None]-R[None]; dm=d-L*jnp.round(d/L); rr=jnp.sqrt(((dm[None]+L*T[:,None,None])**2).sum(-1)+jnp.where(eye>0,1e-8,0)[None]); drop=org&(eye>0)[None]; rs=jnp.where(drop,1.,rr)
            A=jnp.where(drop,0.,(truth.erfc(a*rs)-truth.erfc(truth.ETA*rs))/rs).sum(0)-2*a/jnp.sqrt(jnp.pi)*eye; ri=jnp.sqrt((d**2).sum(-1)+eye); A=A-jnp.where(same&(eye==0),truth.erf(truth.ETA*ri)/ri,0.)
            whole=.5*(q@A@q+(8*jnp.pi/k2*jnp.exp(-k2/81.)/L*((q@jnp.cos(p))**2+(q@jnp.sin(p))**2)).sum()); k=v/L; k2=(k**2).sum(1); p=R@k.T
            return truth.KE*(whole-(4*jnp.pi/L**3*jnp.exp(-k2*W*W/2)/k2*((q@jnp.cos(p))**2+(q@jnp.sin(p))**2)).sum())
        def grown(R,g,L): return f(R*jnp.exp(g),L*jnp.exp(g))
        KV[k]=jax.jit(jax.value_and_grad(grown,(0,1)))
    e,(g,s)=KV[k](jnp.array(x),0.,L); return float(e),-np.array(g),float(s)
def target(L,x):
    e,f,s=near(L,x)
    for t in nets: u,v,w=t(x[None],L,True); e+=u[0]/len(nets); f=f+v[0]/len(nets); s+=w[0]/len(nets)
    return e,s,f
key=lambda L,x:f"{L:.8f} {x[0,0]:.8f} {x[-1,-1]:.8f} {len(x)} {sys.argv[1]} {W} s"      # what was asked of the same networks before is not asked again
t0=time.time(); cache=sys.argv[3]+".targets.npz"; old=dict(np.load(cache)) if os.path.exists(cache) else {}; T={}
for L,x in fr:
    h=key(L,x)
    if h not in T: T[h]=old[h] if h in old else (lambda q:np.concatenate([[q[0],q[1]],q[2].reshape(-1)]))(target(L,x))
np.savez(cache,**T); print("asked in",round(time.time()-t0),"s",flush=True)
D=[(L,x,T[key(L,x)]) for L,x in fr]; rng=np.random.default_rng(1); rng.shuffle(D); hold=D[::10]; D=[d for i,d in enumerate(D) if i%10]
jax.config.update("jax_enable_x64",False); kind=lambda n:jnp.array((np.arange(n)%3>0).astype(int))
def pack(D,cap=None):
    E=[ST.edges(x,L) for L,x,_ in D]; cap=cap or max(len(e[0]) for e in E); P=[ST.pad(e,cap) for e in E]
    return [np.array([x for _,x,_ in D],np.float32),*(np.array([p[k] for p in P]) for k in range(3)),np.array([L for L,_,_ in D],np.float32),np.array([t[0] for *_,t in D],np.float32),np.array([t[2:].reshape(-1,3) for *_,t in D],np.float32),np.array([t[1] for *_,t in D],np.float32)]
sizes=sorted({len(d[1]) for d in D}); groups=[]
for n in sizes:      # alike in neighbours together, so that little of a batch is empty
    I=sorted([d for d in D if len(d[1])==n],key=lambda d:d[0]); 
    for a in range(0,len(I)-BATCH+1,BATCH*8): c=I[a:a+BATCH*8]; groups.append(pack(c))
p=ST.init(jax.random.PRNGKey(0)); st=os.environ.get("START")
if st: p={k:jnp.array(v,jnp.float32) for k,v in np.load(st).items() if k not in("rc","width")}
else:
    X=[]; KK=[]
    for g in groups[::max(1,len(groups)//12)]:
        n=g[0].shape[1]; q=np.array(jax.vmap(lambda r,i,j,S,L:ST.features(p,r,i,j,S,L,kind(n),n))(*[jnp.array(d[:24]) for d in g[:5]])); X.append(q.reshape(-1,q.shape[-1])); KK.append(np.tile(np.array(kind(n)),len(q)))
    X,KK=np.concatenate(X),np.concatenate(KK); p["mu"]=jnp.array([X[KK==k].mean(0) for k in(0,1)]); p["sd"]=jnp.array([X[KK==k].std(0)+1e-3 for k in(0,1)]); p["e0"]=jnp.full(2,float(np.mean([g[5].mean()/g[0].shape[1] for g in groups])))
def predict(p,D): n=D[0].shape[1]; e,(f,s)=jax.vmap(lambda r,i,j,S,L:jax.value_and_grad(lambda r,g:ST.energy(p,r*jnp.exp(g),i,j,S,L*jnp.exp(g),kind(n),n),(0,1))(r,0.))(*D[:5]); return e,-f,s
def loss(p,D): e,f,s=predict(p,D); n=D[0].shape[1]; return ((f-D[6])**2).mean()+300*(((e-D[5])/n)**2).mean()+30*(((s-D[7])/n)**2).mean()
@jax.jit
def step(p,m,v,a,t,D,lr):
    l,g=jax.value_and_grad(loss)(p,D); m=jax.tree.map(lambda a,b:.9*a+.1*b,m,g); v=jax.tree.map(lambda a,b:.99*a+.01*b*b,v,g); q=jax.tree.map(lambda x,a,b:x-lr*(a/(1-.9**t))/(jnp.sqrt(b/(1-.99**t))+1e-6),p,m,v); q={k:p[k] if k in("mu","sd") else q[k] for k in p}; return q,m,v,jax.tree.map(lambda a,b:.998*a+.002*b,a,q),l
m=jax.tree.map(jnp.zeros_like,p); v=m; a=p; t0=time.time(); per=sum(len(g[0])//BATCH for g in groups); tot=PASSES*per; s=0; lr0=float(os.environ.get("LR","3e-3"))
def check(p,D):
    o=[]
    for d in D: e,f,s=(np.array(y) for y in go(p,[jnp.array(q) for q in pack([d],int(2600*(ST.RC/5)**3)*len(d[1])//24)])); o.append(((e[0]-d[2][0])/len(d[1])/EV*1000,np.sqrt(((f[0].reshape(-1)-d[2][2:])**2).mean())/EV*1000,3*18.01528/.602214076*len(d[1])/9/d[0]**3,(d[2][1]-s[0])/3/d[0]**3/1.4393e-5))
    return np.array(o)
go=jax.jit(predict)
for q in range(PASSES):
    ll=0
    for gi in rng.permutation(len(groups)):
        g=groups[gi]; o=rng.permutation(len(g[0]))
        for b in range(0,len(o)-BATCH+1,BATCH): s+=1; p,m,v,a,l=step(p,m,v,a,float(s),[jnp.array(d[o[b:b+BATCH]]) for d in g],lr0*.5*(1+np.cos(np.pi*s/tot))+1e-6); ll+=float(l)
    if q%max(1,PASSES//10)==0 or q==PASSES-1: c=check(a,hold[:60]); print(f"pass {q+1}: loss {ll/per:.2f}; kept back: force off {np.sqrt((c[:,1]**2).mean()):.0f} meV/A, energy {c[:,0].mean():+.2f} scatter {c[:,0].std():.2f} meV an atom, pressure {c[:,3].mean():+.0f} scatter {c[:,3].std():.0f} bar; {time.time()-t0:.0f} s",flush=True)
c=check(a,hold); [print(f"  {lo}-{hi} g/cm3: {k.sum()} kept back, force {np.sqrt((c[k,1]**2).mean()):.0f}, energy {c[k,0].mean():+.2f} scatter {c[k,0].std():.2f}, pressure {c[k,3].mean():+.0f} scatter {c[k,3].std():.0f} bar") for lo,hi in((0,.3),(.3,.7),(.7,.95),(.95,2)) for k in [(c[:,2]>=lo)&(c[:,2]<hi)] if k.sum()>1]
a={k:np.array(x) for k,x in a.items()}; np.savez(sys.argv[3]+".npz",**a,rc=ST.RC,width=W); jax.config.update("jax_enable_x64",True); l,e0=lone(sys.argv[2]); write(sys.argv[3]+".surface",a,ST.RC,W,l,e0,rest(l)); print("written",sys.argv[3])
