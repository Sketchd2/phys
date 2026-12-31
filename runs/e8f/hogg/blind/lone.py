# The shapes of a molecule in the trial's liquid boxes and alone in the gas, both as nuclei move by quantum mechanics on vdW-DF2's own
# energies, for `blind_reference` and `blind_partners`: what a molecule costs to bend and stretch is a part of what holds a liquid, and pairs
# and threes do not have it. **Added on 30 December after the comparison with the measured boiling points**, to find why it missed.
# `lone.py water|ammonia ENERGIES_DIR` -> NAME-lone.txt (lNN of the liquid, gNN of the gas) and lone-NAME.npz (thousands of gas shapes).
import sys,numpy as np,itertools,os
from groups import boxes,molecules,H,KIND
K=627.509474;KB=3.166811563e-6;ME=1822.888486
MASS={1:1.00782503*ME,7:14.0030740*ME,8:15.9949146*ME}
def beads(kelvin):return int(-(-9600//kelvin)),3   # `learned::ring::beads`, below 450 K
def lengths(x):
    # x [..,atoms,3] -> heavy to hydrogen, hydrogen to hydrogen.
    n=x.shape[-2];a=np.stack([np.linalg.norm(x[...,i,:]-x[...,0,:],axis=-1) for i in range(1,n)],-1)
    P=list(itertools.combinations(range(1,n),2));c=np.stack([np.linalg.norm(x[...,i,:]-x[...,j,:],axis=-1) for i,j in P],-1);return a,c
def words(a,c,much):
    # Sums that do not mind which hydrogen is which: of powers, and of a bond with the pairs that hold it.
    n=a.shape[-1];a=1-1.9/a;c=1-3.0/c;P=list(itertools.combinations(range(n),2))
    if n==2:
        s,d,y=a.sum(-1),(a[...,0]-a[...,1])**2,c[...,0];top=6 if much else 2
        return np.stack([s**i*d**j*y**k for i in range(top+1) for j in range(top//2+1) for k in range(top+1) if i+2*j+k<=top],-1)
    p=[(a**k).sum(-1) for k in range(1,6)];q=[(c**k).sum(-1) for k in range(1,5)]
    t=[sum((a[...,i]**k+a[...,j]**k)*c[...,s]**m for s,(i,j) in enumerate(P)) for k,m in((1,1),(2,1),(1,2),(3,1),(2,2),(1,3))]
    e=[sum(a[...,i]*a[...,j]*c[...,s]**m for s,(i,j) in enumerate(P)) for m in(0,1,2)]
    f=[np.ones(a.shape[:-1]),p[0],q[0],p[1],p[0]**2,q[1],p[0]*q[0],t[0]]
    if n>2:f+=[q[0]**2]
    if much:f+=[p[2],p[0]**3,p[0]*p[1],q[2],t[1],t[2],e[1],p[0]**2*q[0],p[0]*q[1],p[3],p[1]**2,q[3],t[3],t[4],t[5],e[2]]
    if much and n>2:f+=[q[0]**3,q[0]*q[1],p[1]*q[0],p[0]*t[0],q[0]*t[0],p[0]*q[0]**2,p[0]**4,q[0]**4]
    return np.stack(f,-1)
def fit(x,e,much,strain):
    X=words(*lengths(x),much);w=1/(1+((e-e.min())/strain)**2);s=np.abs(X).max(0);c=np.linalg.lstsq(X/s*w[:,None],e*w,rcond=1e-9)[0]/s;return c,X@c-e
def main(name,folder):
    each,which,_,_=KIND[name];heat={'water':(330.,420.),'ammonia':(284.,372.)}[name]
    M=boxes(H+'simulation/trial/pc-%s/molecules.txt'%name);x=[];e=[]
    for m,(_,at) in M.items():
        p='%s/%s.txt'%(folder,m)
        if os.path.exists(p):x.append([a[1:4] for a in at]);e.append(float(open(p).read().split('energy')[1].split()[0])*K)
    x=np.array(x);e=np.array(e);e-=e.min();c,off=fit(x,e,True,20);low=e<30
    print(name,len(e),'shapes; fitted to',round(float(off[low].std()),4),'under 30 kcal/mol, of',c.size,'numbers')
    z=[int(a[0]) for a in next(iter(M.values()))[1]];mass=np.array([MASS[q] for q in z])[None,None,:,None];n=len(z)
    def force(x):
        a,cc=lengths(x);h=1e-4;f=np.zeros_like(x);P=list(itertools.combinations(range(1,n),2))
        def V(a,cc):return words(a,cc,True)@c/K
        for i in range(a.shape[-1]):
            d=np.zeros(a.shape[-1]);d[i]=h;g=(V(a+d,cc)-V(a-d,cc))/(2*h);u=(x[...,i+1,:]-x[...,0,:])/a[...,i,None]*g[...,None];f[...,i+1,:]-=u;f[...,0,:]+=u
        for s,(i,j) in enumerate(P):
            d=np.zeros(cc.shape[-1]);d[s]=h;g=(V(a,cc+d)-V(a,cc-d))/(2*h);u=(x[...,i,:]-x[...,j,:])/cc[...,s,None]*g[...,None];f[...,i,:]-=u;f[...,j,:]+=u
        return f
    whole=[];few=[]
    for kelvin in heat:
        # A ring of beads for every nucleus, each way of the ring's moving by itself exact, a thermostat on each.
        B,R=beads(kelvin)[0],48;rng=np.random.default_rng(1);start=x[np.argmin(e)];q=np.repeat(np.repeat(start[None,None],R,0),B,1);T=kelvin*KB;om=B*T
        C=np.array([[np.sqrt((1 if k==0 else 2)/B)*np.cos(2*np.pi*j*k/B) if k<B/2 else (np.sqrt(1/B)*(-1)**j if k==B//2 else np.sqrt(2/B)*np.sin(2*np.pi*j*k/B)) for j in range(B)] for k in range(B)])
        wk=2*om*np.sin(np.arange(B)*np.pi/B);dt=0.25*41.341;g=np.where(wk>0,2*wk,1/(100*41.341));c1=np.exp(-g*dt/2)[None,:,None,None];c2=np.sqrt(1-c1**2)
        co=np.cos(wk*dt)[None,:,None,None];si=np.sin(wk*dt)[None,:,None,None];w=np.where(wk>0,wk,1)[None,:,None,None];zero=(wk==0)[None,:,None,None]
        s=np.sqrt(mass*B*T);p=rng.normal(size=q.shape)*s;f=force(q);keep=[]
        for step in range(9000):
            p=c1*p+c2*s*rng.normal(size=p.shape)
            pp=np.einsum('kj,rjax->rkax',C,np.einsum('kj,rkax->rjax',C,p)+dt/2*f);qq=np.einsum('kj,rjax->rkax',C,q)
            pn=np.where(zero,pp,co*pp-mass*w*si*qq);qq=np.where(zero,qq+dt*pp/mass,si/(mass*w)*pp+co*qq)
            q=np.einsum('kj,rkax->rjax',C,qq);f=force(q);pn+=dt/2*np.einsum('kj,rjax->rkax',C,f);p=c1*pn+c2*s*rng.normal(size=p.shape)
            if step>=1500 and step%150==0:keep.append(q.copy())
        # The runs draw a few beads through the ring, of its slowest waves, and those are what the boxes hold: the gas is drawn alike.
        Q=beads(kelvin)[1];g=np.concatenate(keep);k=np.fft.rfftfreq(B,1/B);F=np.fft.rfft(g,axis=1)[:,:(Q+1)//2]
        few.append(np.fft.irfft(F,Q,axis=1).reshape(-1,n,3)*Q/B);whole.append(g.reshape(-1,n,3))
    gas=np.concatenate(few);full=np.concatenate(whole);np.savez_compressed('lone-%s.npz'%name,gas=gas.astype(np.float32),full=full[::11].astype(np.float32))
    D=boxes(H+'simulation/trial/pc-%s/last.txt'%name);liq=np.array([[a[1:4] for a in m] for b in which for m in molecules(*D[b],each)])
    for what,y in(('liquid',liq),('gas',gas),('  whole',full)):
        a,cc=lengths(y);v=words(a,cc,True)@c;print('%-7s bond %.4f spread %.4f, hydrogens apart %.4f spread %.4f bohr, strain %.3f +- %.3f kcal/mol'%(what,a.mean(),a.std(),cc.mean(),cc.std(),v.mean(),v.std()/len(y)**.5))
    pick=gas[np.random.default_rng(2).choice(len(gas),32,replace=False)]
    with open(name+'-lone.txt','w') as o:
        for k,(l,g) in enumerate(zip(liq,pick)):
            for t,y in(('l',l),('g',g)):
                print('box %s%02d 0 %d'%(t,k,n),file=o)
                for zz,r in zip(z,y-y[0]):print('%d %.8f %.8f %.8f'%(zz,*r),file=o)
if __name__=='__main__':main(*sys.argv[1:])
