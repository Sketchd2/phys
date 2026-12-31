# What each functional has too little or too much for a molecule's own bending and stretching on its way from the gas into the liquid, by the
# reference: `D` of `choose.py` for one molecule. More than nothing: the functional holds the liquid too weakly. `lone_count.py water|ammonia`
# d(shape) = functional less reference is fitted on all shapes that were done; the liquid's mean of d is taken as it is, the gas's from the fit
# over some thousands of gas shapes. `more` counts the liquid by the fit too, over many more of the runs' liquid molecules than were solved.
import sys,os,glob,numpy as np
from groups import boxes,molecules,H
from read import group
from choose import F,K
from lone import lengths,words
def wide(name):
    # The liquid's molecules by boxes: water's from the runs' saved beads (`lone-liquid-water.npz`, the trial's four states), ammonia's from
    # every liquid box of the last ones at 284 to 372 K, as the gas is.
    if name=='water':
        f=np.load('lone-liquid-water.npz');return [f[k][f[k+'i']==b] for k in f if k[-1]!='i' for b in np.unique(f[k+'i'])]
    T={l.split()[0]:[float(v) for v in l.split()[1].split('-')] for l in open(H+'simulation/trial/pc-ammonia/last.conditions') if l.strip()}
    D=boxes(H+'simulation/trial/pc-ammonia/last.txt');return [np.array([[a[1:4] for a in m] for m in molecules(*D[b],4)]) for b,(t,d) in T.items() if 250<t<400 and d>.38]
def main(name):
    W=wide(name);print(name,len(W),'liquid boxes,',sum(map(len,W)),'molecules')
    M=boxes(name+'-lone.txt');gas=np.load('lone-%s.npz'%name)['gas'];R='results/'+name+'-lone-'
    def have(b):return {os.path.basename(p)[:-4]:group(p)['0'] for p in glob.glob(R+b+'/*.txt')}
    part={}
    for p in glob.glob(R+'partners/*.txt'):
        w=[l for l in open(p) if l.startswith('part')][0].split();part[os.path.basename(p)[:-4]]=[float(w[w.index(f)+1]) for f in F]
    t2,t3,t4,cc=have('top2'),have('top3'),have('top4'),have('cc')
    def x(ids):return np.array([[a[1:4] for a in M[i][1]] for i in ids])
    def step(ids,y):
        # liquid less gas of y, and its error by the liquid's scatter; and how well the fit does
        ids=list(ids);y=np.array(y)*K;y=y-y.mean(0);X=words(*lengths(x(ids)),False);c=np.linalg.lstsq(X,y,rcond=None)[0];off=y-X@c
        liq=np.array([i[0]=='l' for i in ids]);g=(words(*lengths(gas),False)@c).mean(0);L=words(*lengths(x(['l%02d'%k for k in range(32)])),False)@c
        n=liq.sum();more=np.array([(words(*lengths(w),False)@c).mean(0) for w in W])
        return more.mean(0)-g,np.sqrt(more.var(0,ddof=1)/len(more)+off.var(0,ddof=X.shape[1])/n),off.std(0,ddof=X.shape[1])
    ids=sorted(set(part)&set(t3)&set(t4));corr=lambda t,i:t[i][1]-t[i][0]
    # Hartree-Fock of the widest set; MP2 carried on from the last two rungs.
    mp2={i:t4[i][0]+(64*corr(t4,i)-27*corr(t3,i))/37 for i in ids}
    print(name,'one molecule, liquid less gas, kcal/mol')
    for what,t in(('top2',t2),('top3',t3),('top4',t4)):
        a=step(ids,[[t[i][0],t[i][1]] for i in ids]);print('  %s: Hartree-Fock %.3f, with MP2 %.3f'%(what,*a[0]))
    a=step(ids,[[mp2[i]] for i in ids]);print('  MP2, carried on: %.3f'%a[0][0])
    j=sorted(set(ids)&set(cc));delta=0;edelta=0
    if len(j)>10:
        a=step(j,[[cc[i][3]-cc[i][1],cc[i][2]-cc[i][1]] for i in j]);delta,edelta=a[0][0],a[1][0];print('  CCSD(T) less MP2 %+.3f +- %.3f, CCSD less MP2 %+.3f, of %d shapes'%(delta,edelta,a[0][1],len(j)))
    a=step(ids,[[part[i][k] for k in range(7)] for i in ids]);print('  the functionals   ',''.join('%9.3f'%v for v in a[0]))
    a=step(ids,[[part[i][k]-mp2[i] for k in range(7)] for i in ids]);D=a[0]-delta
    print('  %-18s'%'',''.join('%9s'%f for f in F));print('  less the reference',''.join('%+9.3f'%v for v in D));print('  its error         ',''.join('%9.3f'%v for v in np.hypot(a[1],edelta)),'  fit off by',' '.join('%.3f'%v for v in a[2]))
    return D
if __name__=='__main__':main(sys.argv[1])
