#!/bin/bash
# What a run of the liquid on this machine has to teach the next small network: the last glimpses of every box that lost a molecule,
# and some 400 arrangements drawn evenly from its states. `gather.sh OUT all-SEED`, as liquid.sh has them in /tmp; pushed as OUT/all-SEED.taught.gz.
cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/hogg/spread/liquid; OUT=$H/$1; D=/tmp/liquid-$2
[ -d $D ] || { echo "no $D"; exit 1; }
ls $D | head -3; ls $D | wc -l
python3 - $D > /tmp/$2.taught <<'P'
import sys,glob,os
D=sys.argv[1]; out=[]
def boxes(f):
    L=open(f).read().split('\n'); i=0
    while i<len(L):
        if L[i].startswith('box '):
            n=int(L[i].split()[3]); yield '\n'.join(L[i:i+1+n]); i+=n
        i+=1
rest=[]
for f in sorted(glob.glob(D+'/*.txt')):
    n=os.path.basename(f)
    if n=='states.txt': continue
    b=list(boxes(f))
    if n.startswith('hole'): print('\n'.join(b)); print(len(b),'glimpses',file=sys.stderr)
    else: rest.append(b)
each=max(1,400//max(1,len(rest)))
k=0
for b in rest:
    s=max(1,len(b)//each); t=b[::s][:each]; k+=len(t)
    if t: print('\n'.join(t))
print(k,'drawn from',len(rest),'states',file=sys.stderr)
P
mkdir -p $OUT; gzip -9 -c /tmp/$2.taught > $OUT/$2.taught.gz; ls -la $OUT/$2.taught.gz
git add $OUT/$2.taught.gz; git commit -q -m "What $2 has to teach"; git push -q origin HEAD:$(git branch --show-current); git log -1 --format='%h %s'
