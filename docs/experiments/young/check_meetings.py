# Follows every rock by name through a NAME-meetings.csv of a disc run from its start (100 rocks, 2.5 Earths): names, mass and momentum.
import sys
R=[l.strip().split(',') for l in open(sys.argv[1])][1:]
alive={i:0.025*5.972e24 for i in range(1,101)}; nxt=101; worst=0;pm=0;ch=0
for r in R:
    b=lambda i:(int(r[i]),[float(x) for x in r[i+1:i+9]])
    A,B=b(7),b(16); n=int(r[25]); L=[b(26+9*k) for k in range(n)]; own=[float(x) for x in r[26+9*n:]]; assert len(own)==n,(len(own),n)
    for i,q in (A,B):
        assert i in alive,i; worst=max(worst,abs(alive[i]/q[0]-1))
    for c in range(5,8): pm=max(pm,abs(sum(q[0]*q[c] for _,q in L)-A[1][0]*A[1][c]-B[1][0]*B[1][c])/((A[1][0]+B[1][0])*1e4))
    if {i for i,_ in L}!={A[0],B[0]}:
        ch+=1; del alive[A[0]],alive[B[0]]
        for i,q in L: assert i==nxt; nxt+=1; alive[i]=q[0]
print(len(R),'meetings',ch,'changed something; names follow; mass off',worst,'momentum off',pm,'alive',len(alive))
