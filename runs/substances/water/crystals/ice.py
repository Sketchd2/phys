"""Ordinary (hexagonal) ice, the crystal the owner chose for water's freezing on 29 December 2026: oxygens at the four places of P6_3/mmc's 4f in the
rectangular cell of eight, hydrogens in an order drawn at random among those with two to every oxygen, one on every bond and no dipole in all.
    python3 ice.py ACROSS DOWN UP SEED G/CM3 > ice.txt       (copies of the eight along each side: 1 1 1 is 8 waters, 2 2 2 is 64)
Only the oxygens' places and which hydrogens go where are put in; lengths, angles and the box are the engine's to find (`learned::crystal`)."""
import sys,numpy as np
BOHR=.529177210903
def places(times,gcm3):
    "the oxygens, A, and the box: c over a as in a crystal of regular tetrahedra, (8/3)^(1/2)"
    a=1.; c=(8/3)**.5; h=np.array([[1/3,2/3,1/16],[2/3,1/3,1/16+.5],[2/3,1/3,-1/16],[1/3,2/3,.5-1/16]])
    x=np.stack([h[:,0]-h[:,1]/2,h[:,1]*3**.5/2,h[:,2]*c],1); cell=np.array([a,a*3**.5,c]); x=np.concatenate([x,x+[a/2,a*3**.5/2,0]])%cell
    x=np.concatenate([x+cell*[i,j,k] for i in range(times[0]) for j in range(times[1]) for k in range(times[2])]); box=cell*times
    by=(len(x)*18.015268/6.02214076e23/gcm3*1e24/box.prod())**(1/3); return x*by,box*by
def order(x,box,rng):
    "for every bond, which of its two oxygens the hydrogen is bound to: closed walks turned round at random until no dipole is left"
    n=len(x); d=x[None]-x[:,None]; bonds=[]; near=1.1*(box.prod()/n)**(1/3)*.866/1.0
    for i in range(n):
        for j in range(i,n):
            for s in np.ndindex(3,3,3):
                v=d[i,j]+box*(np.array(s)-1); r=np.linalg.norm(v)
                if 1e-6<r<near and (i<j or tuple(np.array(s)-1)>(0,0,0)): bonds.append((i,j,v))
    of=[[] for _ in range(n)]
    for b,(i,j,v) in enumerate(bonds): of[i].append(b); of[j].append(b)
    assert all(len(o)==4 for o in of),[len(o) for o in of]
    # Every oxygen has four bonds, so one walk goes over all of them and comes back: two in and two out everywhere.
    out=np.zeros(len(bonds),int); used=np.zeros(len(bonds),bool)
    while not used.all():
        at=start=bonds[np.flatnonzero(~used)[0]][0]
        while True:
            free=[b for b in of[at] if not used[b]]
            if not free: break
            b=free[rng.integers(len(free))]; used[b]=True; i,j,_=bonds[b]; out[b]=0 if at==i else 1; at=j if at==i else i
    points=lambda: sum(v*(1 if o==0 else -1) for (i,j,v),o in zip(bonds,out))
    for turn in range(200000):
        # A walk along the hydrogens until it meets itself, turned round.
        at=rng.integers(n); path=[at]; by=[]
        while True:
            away=[b for b in of[at] if (bonds[b][0]==at)==(out[b]==0) and b not in by and (bonds[b][0]!=bonds[b][1])]
            if not away: break
            b=away[rng.integers(len(away))]; by.append(b); at=bonds[b][1] if bonds[b][0]==at else bonds[b][0]
            if at in path:
                for c in by[path.index(at):]: out[c]=1-out[c]
                break
            path.append(at)
        if turn>50*n and np.abs(points()).max()<1e-6: return bonds,out
    raise SystemExit("no order without a dipole")
if __name__=="__main__":
    times=np.array(list(map(int,sys.argv[1:4]))); seed=int(sys.argv[4]); x,box=places(times,float(sys.argv[5])); bonds,out=order(x,box,np.random.default_rng(seed)); own=[[] for _ in x]
    for (i,j,v),o in zip(bonds,out): (own[i].append(v) if o==0 else own[j].append(-v))
    print("box ice%d-%d %s %d"%(len(x),seed,",".join("%.10f"%(b/BOHR) for b in box),3*len(x)))
    for o,h in zip(x,own):
        assert len(h)==2; print("8 %.8f %.8f %.8f"%tuple(o/BOHR))
        for v in h: print("1 %.8f %.8f %.8f"%tuple((o+v/np.linalg.norm(v)*.9572*1.02)/BOHR))
