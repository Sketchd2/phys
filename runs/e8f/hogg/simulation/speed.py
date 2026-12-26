"""What one energy-and-forces call of a network costs on a processor, and the arithmetic and memory traffic in it (every tensor
operation counted once, 4 bytes a number), which is what carries over to a card.
    speed.py MODEL THREADS COMPILE(0/1) NW:BATCH..."""
import sys,time,warnings,numpy as np,torch; warnings.filterwarnings("ignore")
from mace import data; from mace.tools import torch_geometric,utils,AtomicNumberTable
from ase import Atoms
from torch.utils._python_dispatch import TorchDispatchMode
from torch.utils._pytree import tree_flatten
from torch.utils.flop_counter import flop_registry
class Count(TorchDispatchMode):
    fl=0; by=0
    def __torch_dispatch__(s,f,types,a=(),k=None):
        o=f(*a,**(k or {})); p=f._overloadpacket
        T=lambda x:sum(t.numel() for t in tree_flatten(x)[0] if isinstance(t,torch.Tensor) and t.is_floating_point())
        if not getattr(f,'is_view',False) and p.__name__ not in('view','reshape','expand','permute','detach','transpose','unsqueeze','_unsafe_view','t','select','slice','split','split_with_sizes','squeeze'):
            s.by+=4*(T(o)+T(a)); s.fl+=flop_registry[p](*a,**(k or {}),out_val=o) if p in flop_registry else T(o)
        return o
torch.set_num_threads(int(sys.argv[2])); torch.set_default_dtype(torch.float32)
m=torch.load(sys.argv[1],map_location="cpu",weights_only=False).float(); m.eval()
for p in m.parameters(): p.requires_grad_(False)
z=AtomicNumberTable([1,8]); r=float(m.r_max); rng=np.random.default_rng(1)
sys.path.insert(0,"/home/user/phys/runs/e8f/hogg/surface"); 
W=np.array([[0,0,0],[0.757,0.586,0],[-0.757,0.586,0]])
def water(nw):
    L=(nw*29.915)**(1/3); s=int(np.ceil(nw**(1/3)-1e-9)); o=[]
    for i in range(nw):
        q=np.linalg.qr(rng.normal(size=(3,3)))[0]; o.append(W@q+(np.array([i//s//s,i//s%s,i%s])+.5)*L/s)
    return Atoms("OHH"*nw,positions=np.concatenate(o),cell=[L]*3,pbc=True)
def batch(nw,b):
    ds=[data.AtomicData.from_config(data.config_from_atoms(water(nw)),z_table=z,cutoff=r) for _ in range(b)]
    return next(iter(torch_geometric.dataloader.DataLoader(dataset=ds,batch_size=b,shuffle=False,drop_last=False))).to_dict()
f=torch.jit.script(__import__("e3nn").util.jit.compile(m)) if sys.argv[3]=="1" else m
for a in sys.argv[4:]:
    nw,b=map(int,a.split(":")); d=batch(nw,b); n=3*nw*b; e=d["edge_index"].shape[1]
    for _ in range(4): f(d,compute_force=True)
    t=[]
    while sum(t)<2 or len(t)<3: c=time.time(); f(d,compute_force=True); t.append(time.time()-c)
    fl=""
    if sys.argv[3]=="0":
        with Count() as c: m(d,compute_force=True)
        fl=f"{c.fl/n/1e6:.2f} Mflop and {c.by/n/1e6:.2f} MB moved an atom"
    print(sys.argv[1].split('/')[-1],f"{nw} waters x {b}: {n} atoms, {e/n:.0f} neighbours, median {1e6*np.median(t)/n:.1f} us an atom ({1e3*np.median(t):.0f} ms), {fl}",flush=True)
