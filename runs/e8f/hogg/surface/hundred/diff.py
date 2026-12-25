import sys
def rd(p):
    L=open(p).read().split("\n"); return L
def diff(k):
    a,b=rd(f"../sets/{k}.xyz"),rd(f"../setsmall/{k}.xyz"); import re
    e=float(re.search(r"REF_energy=(\S+)",a[1])[1])-float(re.search(r"REF_energy=(\S+)",b[1])[1]); out=[a[0],re.sub(r"REF_energy=\S+",f"REF_energy={e:.10f}",a[1])]
    for x,y in zip(a[2:26],b[2:26]):
        x,y=x.split(),y.split(); assert x[1:4]==y[1:4]; out.append(" ".join(x[:4]+["%.9f"%(float(p)-float(q)) for p,q in zip(x[4:],y[4:])]))
    return "\n".join(out)+"\n"
test=[3,7,11,15,19,23]; keep=[i for i in range(24) if i not in test]
f=lambda I:"".join(diff("w%02d"%i) for i in I)
open("tr_D18.xyz","w").write(f(keep)); open("va_D18.xyz","w").write(f(keep[:1])); open("te_D18.xyz","w").write(f(test))
open("tr_D9.xyz","w").write(f(keep[::2])); open("va_D9.xyz","w").write(f(keep[:1])); open("te_D9.xyz","w").write(f(test))
