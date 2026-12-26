"""Arrangements the surface itself takes at one state, to measure how far it scatters from the electrons there (`children/simulation.md`, 3).
    state.py NET,NET LONE_RESULTS OUTDIR SEED T DENSITY PS       one chain, a snapshot every 0.6 ps after the first 0.4 of it"""
import sys; from draw import *
if __name__=="__main__":
    S=Surface(sys.argv[1].split(","),sys.argv[2]); o,s,T,rho,ps=sys.argv[3],int(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]),float(sys.argv[7]); n=0
    while (g:=chain(S,"thin",T,rho,np.random.default_rng([373,s,n]),ps,400)) is None: n+=1
    sn,_=g; np.savez(f"{o}/s{s}.npz",kind="thin",T=T,x=rho,L=[a[0] for a in sn],R=[a[1] for a in sn],e=[a[2] for a in sn],f=[a[3] for a in sn],u=[a[4] for a in sn],z=[a[5] for a in sn]); print(s,len(sn),[round(a[2],1) for a in sn],[round(a[5],1) for a in sn],"disagree",[int(a[3]) for a in sn],[round(a[4],1) for a in sn],flush=True)
