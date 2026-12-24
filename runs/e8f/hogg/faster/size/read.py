import numpy as np,glob
out={}
for f in sorted(glob.glob("o-*.npy")):
    x=np.load(f); x=x[:,x.shape[1]//8:]; k=x.shape[1]//10; b=x[:,:10*k].reshape(2,10,k).mean(2); m,e=x.mean(1),b.std(1,ddof=1)/10**.5; w,n=f.split("-")[1:3]; out[w,int(n)]=(m,e); print(w,n,x.shape[1]//20,"ps  U %.3f +- %.3f   P %.0f +- %.0f"%(m[0],e[0],m[1],e[1]))
for n in(8,27,64):
    if ("truth",n) in out and ("cheap",n) in out:
        a,b=out["truth",n],out["cheap",n]; print("difference",n,"U %.3f +- %.3f   P %.0f +- %.0f"%(a[0][0]-b[0][0],np.hypot(a[1][0],b[1][0]),a[0][1]-b[0][1],np.hypot(a[1][1],b[1][1])))
