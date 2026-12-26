import sys,os,random,subprocess,numpy as np
T=[3,7,11,15,19,23,25,29,33,37,41,45]; pool=[i for i in range(50) if i not in T]; base=pool[:12]; rest=pool[12:]
r=lambda i:open(f"../sets/w{i:02d}.xyz").read()
def write(n,I):
    for a,b in (("tr",I),("va",I[:1]),("te",T)): open(f"{a}_{n}.xyz","w").write("".join(map(r,b)))
def train(jobs):
    """(name, set size, seed), two at a time"""
    P=[]
    for n,k,s in jobs:
        e=round(8000/k); P.append(subprocess.Popen(f"bash run3.sh {n} {n} 32 3 {e} {round(e*.7)} 0.005 2 {s} > {n}.log 2>&1",shell=True))
        if len(P)==2: [p.wait() for p in P]; P=[]
    [p.wait() for p in P]
def nets(N):
    from mace.calculators import MACECalculator
    return [MACECalculator(model_paths=f"w_{m}/{m}_stagetwo.model",device="cpu",default_dtype="float32") for m in N]
def forces(C,I):
    from ase.io import read
    o=[]
    for i in I:
        a=read(f"../sets/w{i:02d}.xyz"); f=a.arrays["REF_forces"].copy(); e=a.info["REF_energy"]; q=[]; u=[]
        for c in C: a.calc=c; q.append(1000*(a.get_forces()-f)); u.append((a.get_potential_energy()-e)/24*1000)
        o.append((np.array(q),np.array(u)))
    return o
def tell(n,C):
    R=forces(C,T); q=lambda x:np.sqrt((x**2).mean()); F=np.array([x[0] for x in R]); E=np.array([x[1] for x in R])
    print(n,"each",[int(q(F[:,k])) for k in range(F.shape[1])],"mean of them: force %.0f, energy scatter %.1f; by box"%(q(F.mean(1)),E.mean(1).std(ddof=1)),[int(q(x.mean(0))) for x in F],flush=True)
write("K1",base); write("K2",base); train([("K1",12,1),("K2",12,2)]); C=nets(["K1","K2"]); tell("12 boxes",C)
d=[(np.sqrt(((x[0]-x[0].mean(0))**2).mean()),i) for x,i in zip(forces(C,rest),rest)]; err=[np.sqrt((x[0].mean(0)**2).mean()) for x in forces(C,rest)]
print("disagreement and error over the pool, correlation %.2f"%np.corrcoef([a for a,_ in d],err)[0,1]); sel=[i for _,i in sorted(d,reverse=True)[:12]]; print("picked",sorted(sel),flush=True)
rnd=sorted(random.Random(11).sample(rest,12)); print("random",rnd,"shared",len(set(rnd)&set(sel)),flush=True)
for n,I in (("Q",sel),("R",rnd)): write(n+"1",base+I); write(n+"2",base+I)
train([("Q1",24,1),("R1",24,1),("Q2",24,2),("R2",24,2)])
tell("12 and 12 picked",nets(["Q1","Q2"])); tell("12 and 12 random",nets(["R1","R2"]))
