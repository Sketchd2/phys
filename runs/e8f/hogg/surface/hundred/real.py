import sys; s=open("pick.py").read(); exec(s.split("write(\"K1\"")[0])
import re
cond={l.split()[0]:l for l in open("/home/user/phys/runs/e8f/hogg/surface/hundred/fourth.conditions")}
def forces(C,I):
    from ase.io import read
    o=[]
    for i in I:
        a=read(f"../sets/{i}.xyz"); f=a.arrays["REF_forces"].copy(); e=a.info["REF_energy"]; q=[]; u=[]
        for c in C: a.calc=c; q.append(1000*(a.get_forces()-f)); u.append((a.get_potential_energy()-e)/24*1000)
        o.append((np.array(q),np.array(u),f*1000))
    return o
I=[i for i in sys.argv[2].split(",")]; C=nets(sys.argv[1].split(",")); R=forces(C,I); q=lambda x:float(np.sqrt((x**2).mean()))
for i,(f,e,r) in zip(I,R): print(cond[i][:52] if i in cond else i,"force off %.0f of %.0f, networks disagree %.0f; energy"%(q(f.mean(0)),q(r),q(f-f.mean(0))),np.round(e,1),"mean %+.1f"%e.mean())
F=np.array([x[0].mean(0) for x in R]); E=np.array([x[1].mean() for x in R]); print("ALL: force %.0f meV/A; energy mean %+.2f scatter %.2f meV/atom"%(q(F),E.mean(),E.std(ddof=1)))
