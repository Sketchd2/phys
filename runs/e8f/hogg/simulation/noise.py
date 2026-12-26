"""What a picosecond buys: the error of the energy and the pressure of 27 waters, from `course.py`'s runs, as a smooth function
of temperature and density: log(error x sqrt ps) = a + b 1000/T + c rho + d rho^2. Writes noise.json for `states.py`.
    noise.py OUT"""
import sys,glob,os,json,numpy as np
def error(x):
    """Standard error x sqrt(ps) from the autocorrelation, summed until it is lost in its own noise; samples are 25 fs apart."""
    x=x-x.mean(); n=len(x); f=np.fft.rfft(x,2*n); c=np.fft.irfft(f*np.conj(f))[:n]/np.arange(n,0,-1); c/=c[0]; t=1.
    for k in range(1,n//4):
        t+=2*c[k]
        if k>5*t: break
    return x.std()*(max(t,1)*.025)**.5,max(t,1)*.025
X=[];Y=[]
for f in sorted(glob.glob(sys.argv[1]+"/s-27-*.npy")):
    _,n,T,rho,_=os.path.basename(f)[:-4].split("-"); T,rho=float(T),float(rho); z=np.load(f); z=np.stack([z[:,0],z[:,2]],1); e=[error(z[:,k]) for k in(0,1)]; X.append([1,1000/T,rho,rho**2]); Y.append(np.log([e[0][0],e[1][0]]))
    print(f"{T:5.0f} K {rho:.3f} g/cm3: energy {z[:,0].mean():7.3f}, pressure {z[:,1].mean():7.0f} bar; one ps leaves {e[0][0]:.3f} kcal/mol a water and {e[1][0]:4.0f} bar; memory {e[0][1]:.2f} and {e[1][1]:.2f} ps")
if len(X)>6:
    c,*_=np.linalg.lstsq(np.array(X),np.array(Y),rcond=None); r=np.array(Y)-np.array(X)@c; print("smooth function repeats them to %.0f%% and %.0f%%"%tuple(100*r.std(0))); json.dump(dict(u=list(c[:,0]),p=list(c[:,1])),open(os.path.dirname(os.path.abspath(__file__))+"/noise.json","w"))
