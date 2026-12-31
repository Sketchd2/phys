# Stage 1's draw: pairs and threes out of hundreds of the runs' own liquid boxes, each kind drawn as often as the first trial showed it to
# err (`runs/e8f/hogg/blind-match.md`). `draw.py NAME ATOMS EDGES OUT BOXES..`: `EDGES` four distances in Angstrom, or `own` for multiples of the
# room a molecule has. Writes OUT/NAME-pairs.txt, -threes.txt and -counts.txt (how many of each kind a molecule has, and its error by boxes).
#
# Kinds. p0 to p3: two molecules by the distance of their middles. t0: three, one in touch with both others, those not in touch with each
# other; t1: all in touch; t2: two in touch and a third in the second shell of either, in touch with neither, those of them where it is
# nearest (a quarter) as `t2`, the rest as `t3`. "In touch" is within the first edge.
import sys,math,random,itertools,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from groups import boxes,molecules,moved,B
MASS={1:1.008,6:12.011,7:14.007,8:15.999}
OWN=(1.05,1.37,1.85,2.45)
MANY={'p0':24,'p1':24,'p2':16,'p3':4,'t0':32,'t1':2,'t2':40,'t3':12}
def middle(m):
    # Of its heavy atoms, by mass.
    h=[a for a in m if a[0]>1];w=[MASS[int(a[0])] for a in h];return [sum(x*a[k] for x,a in zip(w,h))/sum(w) for k in(1,2,3)]
def main(name,each,edges,out,files,seed=20270101):
    each=int(each);D=[]
    for f in files:
        for b,(e,at) in boxes(f).items():
            if b[-2:] in('q1','q2'):continue          # one bead of a ring: the others lie almost as it does
            D.append((os.path.basename(f)+':'+b,e,molecules(e,at,each)))
    room=sum(e**3 for _,e,_ in D)/sum(len(M) for *_,M in D)
    E=[x*room**(1/3)*B for x in OWN] if edges=='own' else [float(x) for x in edges.split(',')]
    R=random.Random(seed);got={k:[] for k in MANY};per={k:[] for k in MANY}
    # Every box is gone through; to keep the store small only where the members are is kept.
    for which,(b,e,M) in enumerate(D):
        mid=[middle(m) for m in M];n=len(M);far=int(math.ceil((E[3]/B)/e))+1;shifts=list(itertools.product(range(-far,far+1),repeat=3));here={k:0 for k in MANY};three=[]
        def at(j,t):return [mid[j][k]+e*t[k] for k in range(3)]
        def rab(p,q):return math.dist(p,q)*B
        for i in range(n):
            ring=[]
            for j in range(n):
                for t in shifts:
                    if j==i and t==(0,0,0):continue
                    p=at(j,t);r=rab(mid[i],p)
                    if r<E[3]:
                        k='p%d'%next(k for k in range(4) if r<E[k]);here[k]+=.5;got[k].append((r,which,((i,(0,0,0)),(j,t))))
                    if r<E[0]+E[1]:ring.append((r,(j,t),p))
            near=[x for x in ring if x[0]<E[0]]
            for (r,x,p),(s,y,q) in itertools.combinations(near,2):
                g=rab(p,q);k='t1' if g<E[0] else 't0';here[k]+=1/3 if k=='t1' else 1;got[k].append((r+s+g,which,((i,(0,0,0)),x,y)))
            for r,x,p in near:
                for s,y,q in ring:
                    if s<E[0]:continue
                    g=rab(p,q)
                    if g>=E[0] and min(s,g)<E[1]:three.append((s+g,which,((i,(0,0,0)),x,y)))
        got['t2']+=three;here['t2']+=len(three)/2
        for k in here:per[k].append(here[k]/n)
    got['t2'].sort(key=lambda x:x[0]);c=len(got['t2'])//4;got['t3']=got['t2'][c:];got['t2']=got['t2'][:c]
    m=sum(per['t2'])/len(D);per['t3']=[.75*x for x in per['t2']];per['t2']=[.25*x for x in per['t2']]
    os.makedirs(out,exist_ok=True);files={'p':open('%s/%s-pairs.txt'%(out,name),'w'),'t':open('%s/%s-threes.txt'%(out,name),'w')}
    with open('%s/%s-counts.txt'%(out,name),'w') as c:
        print('# boxes %d, edges %s A, room %.3f A3'%(len(D),' '.join('%.3f'%x for x in E),room*B**3),file=c)
        for k,v in per.items():
            a=sum(v)/len(v);print(k,'%.4f +- %.4f'%(a,(sum((x-a)**2 for x in v)/(len(v)-1)/len(v))**.5),'drawn',MANY[k],file=c)
    for k,many in MANY.items():
        g=sorted(got[k],key=lambda x:x[0])
        # One from each equal part by distance, so that the draw is spread as the kind is.
        for q in range(many):
            r,w,who=R.choice(g[len(g)*q//many:len(g)*(q+1)//many]);b,e,M=D[w];o=M[who[0][0]][0]
            f=files[k[0]];print('box %s%02d 0 %d'%(k,q,each*len(who)),file=f)
            for i,t in who:
                for a in moved(M[i],[e*x for x in t]):print('%d %.8f %.8f %.8f'%(a[0],*[a[c]-o[c] for c in(1,2,3)]),file=f)
if __name__=='__main__':main(*sys.argv[1:5],sys.argv[5:])
