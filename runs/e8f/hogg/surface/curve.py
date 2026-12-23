import sys,time
from learn import *
import os
d,ns,mode,M=sys.argv[1],[int(x) for x in sys.argv[2].split(",")],sys.argv[3],int(sys.argv[4])
tests=[(t,load(t)) for t in ("t8.npz","t64.npz") if os.path.exists(t)]
for n in ns:
    t0=time.time(); s=Surface(mode,M).fit([load(d,n)]); r=[]
    for name,t in tests:
        m,sd,f,F=test(s,t); r.append(f"{name}: energy off {m:+.3f} +- {sd:.3f} kcal/mol/water, force {f:.2f} of {F:.1f}")
    print(d,mode,"RC",RC,"boxes",n,"M",M,"|"," | ".join(r),f"{time.time()-t0:.0f}s",flush=True)
