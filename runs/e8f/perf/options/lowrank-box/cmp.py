import sys,re
def load(f):
    d={'force':{}}
    for l in open(f):
        m=re.match(r'PREC (E_J|E_xc) (\S+)',l)
        if m: d[m.group(1)]=float(m.group(2))
        m=re.match(r'PREC force (\d+) (\S+) (\S+) (\S+)',l)
        if m: d['force'][int(m.group(1))]=[float(m.group(i)) for i in (2,3,4)]
    return d
a,b=load(sys.argv[1]),load(sys.argv[2])
for k in ('E_J','E_xc'):
    if k in a and k in b: print(f"{k}: {a[k]:.15e} vs {b[k]:.15e}  diff {b[k]-a[k]:.3e} rel {(b[k]-a[k])/abs(a[k]):.2e}")
if a['force'] and b['force']:
    diffs=[abs(x-y) for i in a['force'] for x,y in zip(a['force'][i],b['force'][i])]
    big=max(abs(x) for i in a['force'] for x in a['force'][i])
    import math
    print(f"forces: max |diff| {max(diffs):.3e}, rms {math.sqrt(sum(x*x for x in diffs)/len(diffs)):.3e}, largest component {big:.3e}")
