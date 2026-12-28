import sys,glob,os,numpy as np
H="/home/user/phys/runs/e8f/hogg/surface/hundred/"; S="/tmp/claude-0/s/852951123482/scratchpad/"
def boxes(f):
    L=open(f).read().split("\n"); i=0; o={}
    while i<len(L):
        w=L[i].split()
        if len(w)==4 and w[0]=="box": n=int(w[3]); o[w[1]]=(float(w[2]),np.array([l.split()[1:] for l in L[i+1:i+1+n]],float)); i+=n
        i+=1
    return o
A=boxes(H+"turned.txt"); done=[k for k in A if os.path.exists(H+f"results/turned/{k}.txt")]
sig=lambda x:np.sort(np.linalg.norm(x.reshape(-1,3,3)[:,1:]-x.reshape(-1,3,3)[:,:1],axis=-1).ravel())
P=[]
for i,a in enumerate(done):
    for b in done[i+1:]:
        if len(A[a][1])==len(A[b][1]) and np.abs(sig(A[a][1])-sig(A[b][1])).max()<1e-5: P.append((a,b) if A[a][0]<A[b][0] else (b,a))
print(len(done),"solved;",len(P),"pairs"); K=set(open(H+"kept-back.txt").read().split())
for a,b in P: print(a,b,"%.3f"%(A[b][0]/A[a][0]),"density %.3f %.3f"%tuple(3*0+8*18.01528/.602214076/(A[k][0]*.529177)**3 for k in(a,b)),"kept" if a in K and b in K else "one kept" if a in K or b in K else "")
open(S+"pairs.txt","w").write("\n".join(" ".join(p) for p in P))
