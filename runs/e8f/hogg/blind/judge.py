# Judges src/electrons/coupled.rs with an outside program (PySCF 2.15) on the engine's own functions, orbital and fitting
# both, as `DUMP=file blind_reference` writes them. For judging only: nothing here goes into the engine or the trial.
import sys,ast,math,numpy as np
from pyscf import gto,scf,df,cc,mp
def norm(a,l):
    d=1
    for k in range(2*l-1,0,-2): d*=k
    return (2*a/math.pi)**.75*(4*a)**(l/2)/math.sqrt(d)
atoms=[];sh=[];au=[]
for L in open(sys.argv[1]):
    w=L.split(' ',5) if L.startswith('atom') else L.split(' ',5)
    if w[0]=='atom': atoms.append((int(float(w[1])),[float(x) for x in L.split()[2:5]]));continue
    e,c=w[5].split('] [');e=ast.literal_eval(e+']');c=ast.literal_eval('['+c)
    (sh if w[0]=='shell' else au).append((int(w[1]),[float(x) for x in w[2:5]],e,c))
frozen=int(sys.argv[2])
sym={1:'H',6:'C',7:'N',8:'O'}
def basis(sh):
    b={}
    for i,(z,r) in enumerate(atoms):
        b['%s%d'%(sym[z],i)]=[[l]+[[x,y/norm(x,l)] for x,y in zip(e,c)] for l,p,e,c in sh if max(abs(p[k]-r[k]) for k in range(3))<1e-9]
    return b
m=gto.M(atom=[['%s%d'%(sym[z],i),r] for i,(z,r) in enumerate(atoms)],basis=basis(sh),unit='B',cart=True,verbose=0)
f=scf.RHF(m).density_fit(auxbasis=basis(au));f.with_df.auxbasis=basis(au);f.conv_tol=1e-11
from pyscf.scf import addons
f=addons.remove_linear_dep_(f,threshold=1e-8)
f.kernel();c=cc.CCSD(f,frozen=frozen);c.with_df=f.with_df;c.conv_tol=1e-9;c.kernel();t=c.ccsd_t()
print('functions',m.nao,'hf %.10f mp2 %.10f ccsd %.10f triples %.10f'%(f.e_tot,c.emp2,c.e_corr,t))
