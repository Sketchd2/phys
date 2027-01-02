"""Are an ice's waves real, or noise of the forces? `python3 waves-check.py OUT/solved/ MASS,MASS,..` (one mass an atom of the molecule, as 12.011,15.999).
How lopsided the stiffness is, forces against energies, the softest waves, and how far they move with as much noise again. First round of `ice` only."""
import numpy as np,glob,os,sys
def rd(p):
    g=[];e=None
    for l in open(p):
        w=l.split()
        if w and w[0]=='energy':e=float(w[1])
        if w and w[0]=='gradient':g.append([float(x) for x in w[1:4]])
    return e,np.array(g)
D=sys.argv[1].rstrip('/')+'/';mass=[float(x) for x in sys.argv[2].split(',')];atoms=len(mass);name=D
for _ in(0,):
    f=sorted(glob.glob(D+'wavep*.txt'))
    if not f:print(name,'no waves kept');continue
    n=len(f);h=np.zeros((n,n));k=np.zeros(n);r=sorted(glob.glob(D+'rest-*.txt'));e0=min(rd(x)[0] for x in r);net=[]
    for q in range(n):
        ep,gp=rd(D+'wavep%03dz.txt'%q);em,gm=rd(D+'wavem%03dz.txt'%q);h[q]=(gp-gm).ravel()/.1;k[q]=(ep+em-2*e0)/.0025;net+=[gp.sum(0),gm.sum(0)]
    a=(h-h.T)/2;print(name,n,'lopsidedness of the stiffness: rms %.1e max %.1e; diagonal from forces less from energies: rms %.1e'%(np.sqrt((a**2).mean()),abs(a).max(),np.sqrt(((np.diag(h)-k)**2).mean())),'moving all: rms %.1e'%np.sqrt((h.reshape(n,-1,3).sum(1)**2).mean()),'net force rms %.1e'%np.sqrt((np.array(net)**2).mean()))
    M=np.repeat(np.tile(mass,n//3//atoms),3)*1822.888
    def w(h):
        x=np.linalg.eigvalsh((h+h.T)/2/np.sqrt(np.outer(M,M)));x=np.sign(x)*np.sqrt(abs(x))/3.166811563e-6;return np.round(np.sort(x)[:12],0)
    print('   waves',w(h))
    # the crystal moved whole costs nothing: put that in
    u=np.zeros((n,3))
    for i in range(n):u[i,i%3]=1/np.sqrt(n/3)
    Q=np.eye(n)-u@u.T;print('   with moving it whole made free',w(Q@((h+h.T)/2)@Q))
    rng=np.random.default_rng(1);s=np.sqrt((a**2).mean());t=[]
    for _ in range(20):t.append(w((h+h.T)/2+rng.normal(size=(n,n))*s))
    print('   and with as much noise again: lowest five over 20 draws',np.round(np.mean(t,0)[:5]),'+-',np.round(np.std(t,0)[:5]))
