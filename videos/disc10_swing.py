# What a near miss does to the two paths. The star and both worlds are worked out again
# through one miss, by gravity alone, from what the run recorded: the two paths in the save
# before, how near they came and how fast they were going. Which side they went by on is not
# recorded: of thirty-six sides the one is taken whose new paths are nearest to those in the
# next save. The worlds touch at 13,350 km between centres (13,359 by the run’s own density), the one length that makes the
# recorded speeds and distances agree with the speeds on the saved paths (to 10% in all seven).
# python3 disc10_swing.py DATA OUT [--high 540] [--still 5,9]   (after disc10_names.py)
import sys, pickle, subprocess, numpy as np, skia
from multiprocessing import Pool
import csv
import disc10 as D
DATA, OUT = sys.argv[1:3]
TWO = [r for r in (list(map(float, r)) for r in csv.reader(open(f'{DATA}/r10.pass'))) if 1.43e7 < r[0] < 1.697e7 and r[1] > 1.1 and r[2] > .2]
GM=D.MU; GE=3.98600e14; au=1.495979e11; D2=86400.
N=pickle.load(open(f'{DATA}/names.pkl','rb')); S=D.load(f'{DATA}/r10.bin')
def el(r,v):
    R=np.linalg.norm(r);h=np.cross(r,v);e=np.cross(v,h)/GM-r/R;a=1/(2/R-v@v/GM); return np.array([a/au,np.linalg.norm(e),e[0]/1,e[1]/1,2*np.pi*np.sqrt(a**3/GM)/D2])
T={}
for j,(y,a) in enumerate(S):
    if 1.43e7<y<1.61e7: n=list(N['names'][j]); T[y]=[el(a[n.index(q),:3]*au,a[n.index(q),3:6]) for q in (1,39)]
ys=np.array(sorted(T))
def run(r1,v1,r2,v2,g1,g2,T,sgn):
    """star + two, leapfrog with a step that shortens as they near; heliocentric (star taken as fixed)"""
    x=np.array([r1,r2]);v=np.array([v1,v2])*sgn;t=0;out=[(0,x.copy())]
    def acc(x):
        R=np.linalg.norm(x,axis=1)[:,None]; d=x[1]-x[0]; q=(d@d)**1.5; return -GM*x/R**3+np.array([g2*d/q,-g1*d/q])
    a=acc(x)
    while t<T:
        d=np.linalg.norm(x[1]-x[0]); h=min(4000.,.004*d/np.linalg.norm(v[1]-v[0])); v=v+a*h/2;x=x+v*h;a=acc(x);v=v+a*h/2;t+=h;out.append((t,x.copy()))
    return out,x,v*sgn
def work():
    res={}
    for m,row in enumerate(TWO):
        y,m1,m2,vc,dc=row[:5]; n='m%d'%m; Su=1.335e7
        g1,g2=GE*m1,GE*m2; d=dc*Su; i=np.searchsorted(ys,y)-1; fr=[j for j,z in enumerate(S) if z[0]==ys[i]][0]
        nm=list(N['names'][fr]); A,B=[S[fr][1][nm.index(z)] for z in (1,39)]
        vrel,xm=N['ms'][m][3],N['ms'][m][4]*au if np.linalg.norm(N['ms'][m][4])<5 else N['ms'][m][4]
        # velocities each has on its own saved orbit at the meeting point
        k=D.path(np.array([A,B])); E=np.linspace(0,2*np.pi,20001); w=[]
        for z in (0,1):
            kk={a:(b[z:z+1]) for a,b in k.items()}; P=D.at(kk,E[None])[0]*au; j=np.argmin(np.linalg.norm(P-xm,axis=1)); dP=(P[(j+1)%20000]-P[j-1]); R=np.linalg.norm(P[j]); aa=kk['A'][0]*au; w.append(dP/np.linalg.norm(dP)*np.sqrt(GM*(2/R-1/aa)))
        vinf=w[1]-w[0]; vi=np.linalg.norm(vinf); vexp=np.sqrt(max(vc**2-2*(g1+g2)/d,0)); com=(m1*w[0]+m2*w[1])/(m1+m2)
        e0=vinf/vi; u=np.cross(e0,[0,0,1]);u/=np.linalg.norm(u);z=np.cross(e0,u)
        ecc=1+d*vexp**2/(g1+g2); half=np.arcsin(1/ecc)  # half the swing
        best=[]
        for ph in np.radians(np.arange(0,360,10)):
            s=np.cos(ph)*u+np.sin(ph)*z     # the side it goes by on
            # at closest: moving along e0 turned by half the swing towards the other world; 1 sits at 0, 2 at +s side
            dirv=e0*np.cos(half)-s*np.sin(half); rad=s*np.cos(half)+e0*np.sin(half)
            vout=vexp*(e0*np.cos(2*half)-s*np.sin(2*half)); a1=el(xm,com-vout*m2/(m1+m2)); a2=el(xm,com+vout*m1/(m1+m2)); best.append((a1,a2,dirv,rad))
        nxt=T[ys[i+1]]; cost=[abs(b[1][0]-nxt[1][0])+abs(b[0][0]-nxt[0][0]) for b in best]; j=int(np.argmin(cost)); b=best[j]
        s=np.cos(np.radians(j*10))*u+np.sin(np.radians(j*10))*z; r1=xm-b[3]*d*m2/(m1+m2); r2=xm+b[3]*d*m1/(m1+m2); v1=com-b[2]*vc*m2/(m1+m2); v2=com+b[2]*vc*m1/(m1+m2)
        bk,xb,vb=run(r1,v1,r2,v2,g1,g2,(400 if m==1 else 40)*D2,-1); fw,xf,vf=run(r1,v1,r2,v2,g1,g2,(400 if m==1 else 40)*D2,1)
        b1,b2,a1,a2=el(xb[0],vb[0]),el(xb[1],vb[1]),el(xf[0],vf[0]),el(xf[1],vf[1])
        if __name__=='__main__': print(n,int(y),'gap %.2f R'%dc,'v8 save %.0f rec %.0f'%(vi,vexp),'swing %.0f deg'%np.degrees(2*half),'dir',j*10,'| blue year %.0f>%.0f a %.3f>%.3f e %.2f>%.2f | rust year %.0f>%.0f a %.3f>%.3f e %.2f>%.2f'%(b1[4],a1[4],b1[0],a1[0],b1[1],a1[1],b2[4],a2[4],b2[0],a2[0],b2[1],a2[1]),'| saves', '%.3f %.3f > %.3f %.3f'%(T[ys[i]][0][0],T[ys[i]][1][0],nxt[0][0],nxt[1][0]), 'range over sides %.0f-%.0f'%(min(q[1][4] for q in best),max(q[1][4] for q in best)))
        res[n]=dict(y=y,m=(m1,m2),bk=bk,fw=fw,back=(xb,vb),fore=(xf,vf),rad=[Su*z**(1/3)/(m1**(1/3)+m2**(1/3)) for z in (m1,m2)],plane=(e0,s),com=com,xm=xm,yr=(b1[4],a1[4],b2[4],a2[4]),d=d)
    return res

W,H,FPS,LONG=1920,1080,30,24
BLUE,RUST=0xff3987e5,0xffe2714a
CT=np.array([0,6.2,12.4,24]); SAY=[(.5,5.6,'Another miss. They never touch.'),(6.4,12.2,'But gravity swings each of them round as they pass.'),(13,18,'So both come out on new paths.'),(18.4,23.6,'The small one’s year drops from about %.0f days to %.0f.')]
def tau(t):
    """Days from the nearest moment: quick, then slow while they pass, then quick."""
    if t<6.2: u=t/6.2; return -150*(1-u)**1.6-.25
    if t<12.4: return -.25+.5*(t-6.2)/6.2
    u=(t-12.4)/11.6; return .25+235*u**1.5
def start():
    global P,TT,XX
    P=work()['m1']; b=P['bk'][::-1]; w=P['fw'][1:]
    TT=np.array([-t for t,_ in b]+[t for t,_ in w])/D2; XX=np.array([x for _,x in b]+[x for _,x in w])
def where(d): return np.stack([[np.interp(d,TT,XX[:,q,c]) for c in range(3)] for q in (0,1)])
def see(x):
    x=np.asarray(x)/au; a=np.arctan2(*P['xm'][:2][::-1])-.35; c,s=np.cos(-a),np.sin(-a)
    return np.stack([640+560*(x[...,0]*c-x[...,1]*s),470-560*.86*(x[...,0]*s+x[...,1]*c)],-1)
def line(cv,pts,col,w,al,dash=False):
    if al<=.01 or len(pts)<2: return
    p=D.paint(col,Style=skia.Paint.kStroke_Style,StrokeWidth=w); p.setAlphaf(float(al))
    if dash: p.setPathEffect(skia.DashPathEffect.Make([12,12],0))
    g=skia.Path(); g.addPoly([skia.Point(float(a),float(b)) for a,b in pts],False); cv.drawPath(g,p)
def frame(j):
    sf=skia.Surface(int(W*HIGH/1080),HIGH); cv=sf.getCanvas(); cv.scale(HIGH/1080,HIGH/1080); draw(cv,j/FPS); return sf.makeImageSnapshot()
def draw(cv,t,say=True):
    d=tau(t); cv.clear(D.BG); sm=D.smooth
    D.text(cv,'Re: Creation · worked out from real engine output',60,60,21,'m',D.DIM); D.text(cv,'false colours; worlds not to scale with their paths',60,88,21,'m',D.DIM)
    new=sm((t-12.4)/1.5); y=P['yr']
    for q,col in ((0,BLUE),(1,RUST)):
        o=np.linspace(-y[2*q]-.3,-.3,300); line(cv,see(np.stack([[np.interp(o,TT,XX[:,q,c]) for c in range(3)]])[0].T),col,3,.8-.4*new,new>.01)
        if d>.25: o=np.linspace(.2,min(d,y[2*q+1]),max(3,int(d*2))); line(cv,see(np.stack([np.interp(o,TT,XX[:,q,c]) for c in range(3)],-1)),col,4.5,1)
    c=see(np.zeros(3)); cv.drawCircle(float(c[0]),float(c[1]),46,skia.Paint(AntiAlias=True,Shader=skia.GradientShader.MakeRadial((float(c[0]),float(c[1])),46,[0xffffffff,0xffffe3a8,0x66ffb44a,0x00ff9020],[0,.16,.34,1])))
    X=see(where(d))
    for q,col,r in ((0,BLUE,15),(1,RUST,9)): cv.drawCircle(float(X[q,0]),float(X[q,1]),r,D.paint(col))
    z=sm((t-5)/1)*(1-sm((t-12.6)/1))
    if z>.01:  # close up, seen square on to the swing, riding along with the pair
        cx,cy,rr=1560,430,300; layer=skia.Paint(); layer.setAlphaf(float(z)); cv.saveLayer(None,layer)
        m=see(P['xm']); pr=D.paint(D.DIM,Style=skia.Paint.kStroke_Style,StrokeWidth=3); cv.drawCircle(float(m[0]),float(m[1]),30,pr); cv.drawLine(float(m[0])+30,float(m[1]),cx-rr,cy,pr)
        cv.drawCircle(cx,cy,rr,D.paint(0xff000000)); cv.save(); g=skia.Path(); g.addCircle(cx,cy,rr); cv.clipPath(g,doAntiAlias=True)
        e0,s=P['plane']; m1,m2=P['m']; k=rr/(4.4*sum(P['rad'])); o=np.linspace(-.25,.25,400)
        A=np.stack([[np.interp(o,TT,XX[:,q,c]) for c in range(3)] for q in (0,1)]).transpose(0,2,1); cm=(A[0]*m1+A[1]*m2)/(m1+m2); A=A-cm
        V=np.stack([cx+k*(A@e0),cy-k*(A@s)],-1); n=int(np.clip((d+.25)/.5,0,1)*399)
        for q,col in ((0,BLUE),(1,RUST)): line(cv,V[q][:n+1],col,3,.7); cv.drawCircle(float(V[q,n,0]),float(V[q,n,1]),float(P['rad'][q]*k),D.paint(col))
        cv.restore(); cv.drawCircle(cx,cy,rr,pr); D.text(cv,'the same place, closer, over 12 hours',cx,cy+rr+44,26,'s',D.DIM,mid=True); cv.restore()
    D.text(cv,f"year {int(P['y']//1000)*1000:,}",1330,70,44,'mb') if z<.5 else D.text(cv,f"year {int(P['y']//1000)*1000:,}",1330,70,44,'mb')
    al=sm((t-14)/1.2)
    for q,col,nm,yy in ((0,BLUE,'1.11 Earths',330),(1,RUST,'0.22 Earths',560)):
        if al>.01: p=D.paint(col); p.setAlphaf(float(al)); cv.drawCircle(1380,yy,46 if q==0 else 27,p); D.text(cv,nm,1460,yy-12,34,'sb',alpha=al); D.text(cv,f'its year: {y[2*q]:.0f} days, now {y[2*q+1]:.0f}',1460,yy+30,28,'s',D.DIM,alpha=al)
    for a,b,w in SAY if say else ():
        v=sm((t-a)/.4)*(1-sm((t-b+.4)/.4))
        if v>.01: D.text(cv,w%(y[2],y[3]) if '%' in w else w,960,1000,42,'sb',mid=True,alpha=v)
def piece(a):
    D.start(f'{DATA}/r10.bin',f'{DATA}/r10.csv'); start(); p=subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','bgra','-s',f'{int(W*HIGH/1080)}x{HIGH}','-r',str(FPS),'-i','-','-c:v','libx264','-crf','17','-pix_fmt','yuv420p',f'{OUT}.{a[0]}.mp4'],stdin=subprocess.PIPE)
    for j in range(*a): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); p.wait(); return f'{OUT}.{a[0]}.mp4'
HIGH=int(sys.argv[sys.argv.index('--high')+1]) if '--high' in sys.argv else 540
if __name__=='__main__':
    if '--still' in sys.argv:
        D.start(f'{DATA}/r10.bin',f'{DATA}/r10.csv'); start()
        for s in sys.argv[sys.argv.index('--still')+1].split(','): frame(int(float(s)*FPS)).save(f'{OUT}.{s}.png',skia.kPNG)
    else:
        n=LONG*FPS
        with Pool(3) as p: fs=p.map(piece,[(a,min(n,a+120)) for a in range(0,n,120)],1)
        open(OUT+'.txt','w').write(''.join(f"file '{q}'\n" for q in fs)); subprocess.run(['ffmpeg','-v','error','-y','-f','concat','-safe','0','-i',OUT+'.txt','-c','copy','-movflags','+faststart',OUT],check=True)
