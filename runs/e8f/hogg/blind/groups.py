# Pairs and threes as they lie in the runs' own boxes, drawn by chance and written for `blind_reference` and `blind_partners`.
# `groups.py` -> water-pairs.txt, ammonia-pairs.txt, water-threes.txt, ammonia-threes.txt and counts.txt (how many of each kind a
# molecule has). The draw is a seed's and was made before any energy was seen.
import math,random,itertools
H='/home/user/phys/runs/e8f/hogg/'
B=0.529177210903
def boxes(p):
    L=open(p).read().split('\n');i=0;d={}
    while i<len(L):
        w=L[i].split()
        if not w:i+=1;continue
        n=int(w[3]);d[w[1]]=(float(w[2]),[list(map(float,x.split())) for x in L[i+1:i+1+n]]);i+=n+1
    return d
def molecules(e,at,each):
    out=[]
    for i in range(0,len(at),each):
        q=at[i:i+each];o=q[0]
        whole=[[a[0]]+[a[k]-e*round((a[k]-o[k])/e) for k in (1,2,3)] for a in q]
        sh=[e*math.floor(o[k]/e) for k in (1,2,3)]
        out.append([[a[0]]+[a[k]-sh[k-1] for k in (1,2,3)] for a in whole])
    return out
def moved(m,t):return [[a[0]]+[a[k+1]+t[k] for k in range(3)] for a in m]
def far(a,b):return math.dist(a[0][1:],b[0][1:])*B
# Shells by the distance of the heavy atoms, Angstrom: the first holds the nearest neighbours, and how many are drawn of each.
KIND={'water':(3,['l12','l13','l18','l19'],[0,3.3,4.4,6.0,8.0],[16,10,8,5]),
      'ammonia':(4,['l07','l08','l12','l13'],[0,3.8,4.8,6.4,8.4],[16,10,8,5])}
if __name__=="__main__":
  count=open('counts.txt','w')
  for name,(each,which,edge,draw) in KIND.items():
      D=boxes(H+'simulation/trial/pc-%s/last.txt'%name);R=random.Random(20261230)
      shells=[[] for _ in draw];two=[[],[]]
      for b in which:
          e,at=D[b];M=molecules(e,at,each);n=len(M)
          near=[]
          for i in range(n):
              mine=[]
              for j in range(n):
                  for t in itertools.product((-2,-1,0,1,2),repeat=3):
                      if i==j and t==(0,0,0):continue
                      o=moved(M[j],[e*x for x in t]);r=far(M[i],o)
                      if r<edge[-1]:
                          k=next(k for k in range(len(draw)) if r<edge[k+1]);shells[k].append((b,i,j,t,r,[M[i],o]))
                          if k==0:mine.append(((j,t),o))
              near.append(mine)
          # Threes: a molecule and two of its nearest. If those two are near each other as well the three is met from each of its members.
          for i in range(n):
              for (x,ox),(y,oy) in itertools.combinations(near[i],2):
                  closed=far(ox,oy)<edge[1];two[closed].append((b,i,x,y,far(ox,oy),[M[i],ox,oy]))
      mol=8*len(which)
      for k,s in enumerate(shells):print(name,'pairs',edge[k],edge[k+1],'a molecule',len(s)/2/mol,file=count)
      print(name,'threes open a molecule',len(two[0])/mol,'closed',len(two[1])/3/mol,file=count)
      f=open(name+'-pairs.txt','w')
      for k,s in enumerate(shells):
          # Spread evenly over the shell by distance, one drawn at random from each equal part.
          s.sort(key=lambda x:x[4]);n=draw[k]
          for q in range(n):
              part=s[len(s)*q//n:len(s)*(q+1)//n];g=R.choice(part);print('box %s%d%02d 0 %d'%('p',k,q,2*each),file=f)
              for m in g[5]:
                  for a in m:print('%d %.8f %.8f %.8f'%(a[0],*[a[c]-g[5][0][0][c] for c in (1,2,3)]),file=f)
      f=open(name+'-threes.txt','w')
      for closed,n in((0,24),(1,8)):
          s=two[closed];s.sort(key=lambda x:x[4])
          for q in range(n):
              part=s[len(s)*q//n:len(s)*(q+1)//n]
              if not part:continue
              g=R.choice(part);print('box %s%d%02d 0 %d'%('t',closed,q,3*each),file=f)
              for m in g[5]:
                  for a in m:print('%d %.8f %.8f %.8f'%(a[0],*[a[c]-g[5][0][0][c] for c in (1,2,3)]),file=f)
