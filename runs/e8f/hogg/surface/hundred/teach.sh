# NAME: teach two networks (5 and 6.5 A) on every solved box but those kept back
N=$1; cd /home/user/phys; S=/tmp/claude-0/s/852951123482/scratchpad; H=runs/e8f/hogg/surface/hundred; P=$S/res/runs/pc/results
git fetch -q origin; git archive origin/claude/pc-results runs/pc/results | tar x -C $S/res; for j in 018-chosen 019-chosen-again; do [ -d $P/$j ] && cp $P/$j/[zx]*.txt $H/results/drawn/ 2>/dev/null; done; cp $P/014-boxes-drawn/y*.txt $H/results/drawn/
grep -L "converged true" $H/results/drawn/*; rm -rf $S/setsn; mkdir $S/setsn; $S/mv/bin/python3 $H/sets.py $P/008-lone-df2 $S/setsn $H/results/again=$H/first.txt $H/results/again=$H/rest.txt $H/results/drawn=$H/fourth.txt $H/results/drawn=$H/fifth.txt $H/results/drawn=$H/sixth.txt $H/results/state373=$H/state373.txt | cut -c60-
cp $S/setsn/*.xyz $S/sets/; cd $S/mace; N=$N python3 - <<'P'
import glob,os
N=os.environ["N"]; T=["y%02d"%i for i in range(7)]+["s%02d"%i for i in range(12)]+["x%02d"%i for i in range(8)]; r=lambda k:open(f"../setsn/{k}.xyz").read()
A=sorted(os.path.basename(f)[:-4] for f in glob.glob("../setsn/*.xyz")); K=[k for k in A if k not in T]; Te=[k for k in A if k in T]
L=open("tr_N1.xyz").read().split("\n"); i=0; fr=""
while i<len(L) and L[i]:
    n=int(L[i]); b=L[i:i+n+2]; i+=n+2
    if "name=far" in b[1]: fr+="\n".join(b)+"\n"
print(len(K),"to learn from",len(Te),"kept back"); n=len(K)+3; e=round(18000/n); k=max(20,round(4500/n))
import re
for m,run,old in ((N+"a","run3.sh","ggM1.sh"),(N+"b","run65.sh","ggW1.sh")):
    for x in(m,m+"s"):
        for a,I in(("tr",K),("va",K[:1]),("te",Te)): open(f"{a}_{x}.xyz","w").write("".join(map(r,I))+(fr if a=="tr" else ""))
    open(f"gg{m}.sh","w").write(re.sub(r"w_\w+/\w+_stagetwo",f"w_{m}/{m}_stagetwo",open(old).read()))
    open(f"all{m}.sh","w").write(f"bash {run} {m} {m} 32 3 {e} {round(e*.7)} 0.005 2 1 > {m}.log 2>&1\nbash gg{m}.sh {m}s {m}s 32 3 {k} {k//2} 0.0002 2 > {m}s.log 2>&1\n")
P
for m in ${N}a ${N}b; do nohup bash all$m.sh >/dev/null 2>&1 & done; sleep 20; tail -qn1 ${N}a.log ${N}b.log | cut -c1-110
