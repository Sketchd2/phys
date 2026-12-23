import re,sys,numpy as np
def rd(f): 
    o=[];
    for b in re.split(r"\n(?=step\d+ )","\n"+open(f).read())[1:]:
        g=[[float(x) for x in l.split()[1:]] for l in b.split("\n") if l.startswith("G ")]
        if g: o.append((float(re.search(r": (-\S+) in",b)[1]),np.array(g),int(re.search(r"in (\d+) it",b)[1])))
    return o
def pos(f):
    L=open(f).read().split("\n");o=[];i=0
    while i<len(L) and L[i]: n=int(L[i].split()[3]); o.append(np.array([[float(x) for x in l.split()[1:]] for l in L[i+1:i+1+n]])); i+=n+1
    return o
def along(f,p):
    r,x=rd(f),pos(p)
    for k in range(len(r)-1): d=x[k+1]-x[k]; w=((r[k][1]+r[k+1][1])/2*d).sum(); print("  step",k,"to",k+1,"energy change %.3e, from the forces %.3e, apart %.1e Ha"%(r[k+1][0]-r[k][0],w,r[k+1][0]-r[k][0]-w))
if __name__=="__main__":
    a=rd("rst/f-1e-9.txt")
    for t in("1e-7","1e-5"):
        b=rd(f"rst/f-{t}.txt"); print(t,[(y[2],"dE %.0e dF %.0e"%(y[0]-x[0],abs(x[1]-y[1]).max())) for x,y in zip(a,b)])
    print("two waters"); along("rst/f-1e-9.txt","p24.txt")
