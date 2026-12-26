"""The next boxes to solve, out of what `draw.py` drew.   choose.py DRAWN OUT.txt TESTS PICKS NAME
First TESTS conditions at random, kind by kind as they were drawn: kept back, a test on arrangements that can exist. Of the rest, one
snapshot a condition at most, those the networks disagree on most: force and energy each over its own typical size, the larger counting.
Conditions named in the files SKIP=A.conditions,B.conditions (drawn from the same directory) are left out.
A snapshot whose energy its own chain does not give (|z| over 2.5) is passed over."""
import sys,glob,os,numpy as np
B=0.529177210903; d,out,nt,np_,name=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]; C=[]
skip={l.split("from ")[1].split()[0] for f in os.environ.get("SKIP","").split(",") if f for l in open(f)}
for f in sorted(glob.glob(d+"/c*.npz")):
    if os.path.basename(f)[:-4] in skip: continue
    a=np.load(f)
    for i in range(len(a["L"])): C.append(dict(c=os.path.basename(f)[:-4],k=str(a["kind"]),T=float(a["T"]),x=float(a["x"]),L=float(a["L"][i]),R=a["R"][i],e=float(a["e"][i]),f=float(a["f"][i]),u=float(a["u"][i]),z=float(a["z"][i])))
bad=[c for c in C if abs(c["z"])>2.5]; C=[c for c in C if abs(c["z"])<=2.5]; print(len(C),"snapshots;",len(bad),"passed over:",[(c["c"],round(c["z"],1)) for c in bad])
rng=np.random.default_rng(12); kinds=sorted({c["k"] for c in C}); conds={k:sorted({c["c"] for c in C if c["k"]==k}) for k in kinds}; tot=sum(map(len,conds.values())); test=[]
for k in kinds: test+=list(rng.permutation(conds[k])[:round(nt*len(conds[k])/tot)])
T=[rng.choice([c for c in C if c["c"]==t]) for t in test]; rest=[c for c in C if c["c"] not in test]; mf,mu=(np.median([c[q] for c in rest]) for q in "fu")
for c in rest: c["s"]=max(c["f"]/mf,c["u"]/mu)
P=[]; seen=set()
for c in sorted(rest,key=lambda c:-c["s"]):
    if c["c"] not in seen and len(P)<np_: P.append(c); seen.add(c["c"])
with open(out,"w") as h, open(out.replace(".txt",".conditions"),"w") as g:
    for n,(role,c) in enumerate([("test",c) for c in T]+[("pick",c) for c in P]):
        i=f"{name}{n:02d}"; h.write(f"box {i} {c['L']/B:.10f} 24\n")
        for j,x in enumerate(c["R"]): h.write("%d %.10f %.10f %.10f\n"%((8 if j%3==0 else 1),*(x/B)))
        s=f"{i} {role} {c['k']:6s} {c['T']:4.0f} K {c['x']:7.3g} {'g/cm3' if c['k']=='thin' else 'bar  '} {8*18.01528/0.602214076/c['L']**3:.3f} g/cm3; between {c['e']:6.2f}; disagree {c['f']:3.0f} meV/A {c['u']:.1f} meV/atom; from {c['c']}"; print(s); g.write(s+"\n")
