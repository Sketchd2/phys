from pilot import *
W=arrangements(PI+"/boxes.txt"); R={k:v for k,v in results("../pres").items() if k[:2]=="tr" and k!="train29"}; L=W["train00"][0]; ks=sorted(R); p=[ks[i] for i in np.random.default_rng(0).permutation(len(ks))]
pack=lambda c:(8,L,np.array([W[k][1] for k in c]),np.array([R[k][0] for k in c]),np.array([R[k][1] for k in c]))
def split(X,F):
    X=X.reshape(-1,3,3);F=F.reshape(-1,3,3); u=X[:,1:]-X[:,:1]; u/=np.linalg.norm(u,axis=2,keepdims=True); al=(F[:,1:]*u).sum(2); pe=F[:,1:]-al[...,None]*u; net=F.sum(1); return al,pe,net
def show(t,X,F): al,pe,net=split(X,F); r=lambda x:np.sqrt((x**2).mean()); print(t,"H along its bond %.2f, H across %.2f, whole molecule %.2f (per component)"%(r(al),r(pe)*1.5**.5,r(net)),flush=True)
g=jax.jit(jax.grad(lone)); X=np.array([W[k][1] for k in p]); T=np.array([R[k][1]+np.array(g(jnp.array(W[k][1]))) for k in p]); show("size:            ",X,T)
def res(tr,te,**kw):
    s=LR.Surface("lr",300).fit([pack(tr)],sE=.1,sF=float(kw.get("sF",1.0))); e=jax.jit(jax.value_and_grad(s.energy(8,L))); d=[];a=[]
    for k in te: E,G=e(jnp.array(W[k][1])); d.append(-np.array(G)-R[k][1]); a.append((float(E)-R[k][0])/8)
    return np.array(d),np.array(a)
d,a=res(p,p); show("left on the seen:",X,d); print("  energy rms %.3f"%np.sqrt((a**2).mean()))
d=[];
for q in range(5): out=p[q::5]; x,_=res([k for k in p if k not in out],out); d.append((out,x))
X2=np.array([W[k][1] for o,_ in d for k in o]); show("left on unseen:  ",X2,np.concatenate([x for _,x in d]))
