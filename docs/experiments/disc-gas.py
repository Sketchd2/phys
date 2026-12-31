import math as m
G,Ms,AU,yr,k,mh,sig=6.674e-11,1.989e30,1.496e11,3.156e7,1.381e-23,1.673e-27,5.67e-8
Rs,Ls=1.7*6.96e8,1.0*3.83e26   # a sun a million years old, roughly
mu,gam=2.34,1.4
print("  AU   T   h/r  gas kg/m2 | cools, over a radian: 1um grains, 1mm | needs under | alpha to drain in 3 Myr | mol. alpha | drift St=.01, .1 m/s, yr to fall in(.1)| Q")
for r in (.3,1,3,5,10,30):
    R=r*AU; Om=m.sqrt(G*Ms/R**3)
    T=100.
    for _ in range(200):                      # starlight on a flared disc, half goes in
        cs=m.sqrt(k*T/mu/mh); h=cs/Om/R; ang=0.4*Rs/R+4*h*2/7
        T=(0.5*ang*Ls/(4*m.pi*R*R)/sig)**.25*.5+.5*T
    S=17000*r**-1.5 if r<=30 else 0
    S=17000/r                                  # spread as 1/r, .05 Msun or so to 60 AU
    H=h*R; rho=S/(m.sqrt(2*m.pi)*H); cv=k/(mu*mh)/(gam-1)
    out=[]
    for a in (1e-6,1e-3):
        lam=2.9e-3/T; Q=min(1,2*m.pi*a/lam)
        kap=.01*3/(4*1600*a)*Q
        thin=cv/(16*kap*sig*T**3)
        kk=2*m.pi/H; thick=3*kap*rho**2*cv/(16*sig*T**3)/kk**2
        out.append((thin+thick)*Om)
    q=.43; need=h*q/(gam-1)
    al=R*R/(3e6*yr)/(h*h*R*R*Om)
    dm=2.9e-10*(1); lamf=mu*mh/(rho*2e-19); mol=.5*m.sqrt(8/m.pi)*cs*lamf/(cs*H)
    eta=.5*h*h*(1+.5*(3-q)+0)*1.0; v=eta*Om*R
    d=[2*st*v/(1+st*st) for st in(.01,.1)]
    print(f"{r:5} {T:5.0f} {h:.3f} {S:7.0f} | {out[0]:9.2g} {out[1]:9.2g} | {need:.3f} | {al:.1e} | {mol:.0e} | {d[0]:.2f} {d[1]:.1f} {R/d[1]/yr:.0f} | {cs*Om/(m.pi*G*S):.1f}  wind {2*v:.0f} m/s")
print("mass to 60 AU, Msun", 2*m.pi*17000*AU*60*AU/Ms)
for T in (4300,5800,9000,12000):
    x=13.6*1.602e-19/(k*T); f=2*m.pi/9e16*(k*T/6.626e-34)**3*m.exp(-x)*(x*x+2*x+2)
    N=f*4*m.pi*Rs**2*(1 if T<6000 else .01); print(T,"K ionising /s %.1e -> gas lost Msun/yr %.1e"%(N,1.6e-10*(N/1e41)**.5))
