# A hit that leaves more rocks than it found, in one shot: collision 202 of disc 10. In from
# the two paths round the star to the two rocks; they tear each other open and their own weight
# draws each back together; and out again with the pieces as they go their own ways.
#   MASS1=.05465 MASS2=.05062 SPEED=9822 ANGLE=24.3 COUNT=1600 HOURS=24 FRAMES=960 FROM=2 FLOOR=2.986e22 OUT=long/q1600.bin planet_hit > long/q1600_24.txt
# Before the hit the two go round on the paths in the save before it. After it, each piece goes
# round on the path that its own speed in that run gives it, from where the two hit. Which side
# the blow fell on is not recorded: the side is taken whose two big pieces come nearest to the
# paths the long run has for them in its next save. Pieces lighter than a fifth of a first rock
# are what the disc itself makes of loose debris: gathered into a few by the way it flew, which
# is a rule and not a law. Pull between pieces is left out once they are a day apart.
#   python3 disc10_reform.py OUT [HIGH] [stills: 1,2,3]     from the folder with the data
# disc10_film.py draws it as one of its parts: start(film), then draw(canvas, seconds, False).
import sys, disc10 as D, closeup as C, disc10_look as V, numpy as np, skia, subprocess, os
from multiprocessing import Pool
HI=720
K=201; RUN='q1600'; RATE=40; LONG=42; W,H=1920,1080; AU=D.AU; GM=D.MU; HR=3600.; sm=D.smooth; EARTH=5.972e24
SAY=((.5,4.5,'Meanwhile, elsewhere:\nsometimes, two rocks become many.'),(5,8.8,'These two are about to meet.'),(10.2,13.6,'They tear each other open.'),(14.4,18.4,'But each one’s own gravity\npulls most of it back together.'),(19.2,23.2,'And what got away goes off on its own.'),(26.5,30.5,'Two paths have become seven.'),(30.9,35.3,'For now, they all lead back near the place\nwhere they began.'),(35.6,41.4,'In the full run, two of the small ones\nwent on to hit the blue world.'))
PAL=[0xffd9b65c,0xff9fc4b6,0xffe76f51,0xffffe08a,0xfff7b7a3,0xffd98fb0,0xffb8d080]
KEY=np.array([(0,-3000,6.4e11,0),(4,-1150,6.4e11,0),(6.2,-90,2.4e10,0),(7.6,-10,5.5e8,0),(8.8,-1.1,6e7,0),(9.6,-.12,2.9e7,0),(9.9,0,2.9e7,0),(12.2,.8,4.5e7,0),(14.8,2.7,7e7,.1),(17.2,5.2,3.2e7,1),(21,11,3.1e7,1),(23.2,19,3.6e8,.3),(25.6,80,7e9,0),(28.6,800,6.4e11,0),(31,1900,6.4e11,0),(42,9300,6.4e11,0)])
def cam(t):
    """Hours from the moment they touch, how wide the picture is (m), and how far it has gone over to the one rock."""
    z=t+np.linspace(-.5,.5,31); w=1-np.abs(np.linspace(-1,1,31))+.03; w/=w.sum(); T=KEY[:,0]
    s=(np.interp(z,T,np.sign(KEY[:,1])*np.log1p(np.abs(KEY[:,1])*4))*w).sum(); return np.sign(s)*np.expm1(abs(s))/4,float(np.exp((np.interp(z,T,np.log(KEY[:,2]))*w).sum())),float((np.interp(z,T,KEY[:,3])*w).sum())
class Path:
    def __init__(o,r,v,at=0.):
        o.r,o.v=r,v; R=np.linalg.norm(r); h=np.cross(r,v); e=np.cross(v,h)/GM-r/R; o.e=np.linalg.norm(e); o.a=1/(2/R-v@v/GM); o.P=e/o.e; o.Q=np.cross(h/np.linalg.norm(h),o.P); o.b=o.a*np.sqrt(1-o.e**2); o.E=np.arctan2(r@o.Q/o.b,r@o.P/o.a+o.e); o.n=np.sqrt(GM/o.a**3); o.M=o.E-o.e*np.sin(o.E)-o.n*at
    def at(o,E): E=np.asarray(E,float); return o.a*(np.cos(E)-o.e)[...,None]*o.P+o.b*np.sin(E)[...,None]*o.Q
    def ecc(o,s):
        M=o.M+o.n*s; E=M
        for _ in range(30): E=E-(E-o.e*np.sin(E)-M)/(1-o.e*np.cos(E))
        return E
    def line(o,s):
        z=np.concatenate([-np.unique(np.r_[np.geomspace(1e-7,np.pi,120),np.linspace(.01,np.pi,240)])[::-1],[0],np.unique(np.r_[np.geomspace(1e-7,np.pi,120),np.linspace(.01,np.pi,240)])]); return o.at(o.ecc(s)+z)
def start(film=None):
    global F,LI,COL,CL,i,X,PRE,COM,POST,PM,TC,BAS,TR,BLUE,DUST,MV,REL0,ROT,PR,f
    if film is None: import disc10_film as film; film.start()
    f=film
    F=C.read(f'{f.DATA}/long/{RUN}.bin').copy(); N=V.N; r=f.ROWS[K]; s=F[0,:,7]==1; i=int(np.searchsorted(D.Y,r[0])); a,b=(int(q) for q in N['hits'][K][1:3]); X=N['hits'][K][3]['x']*AU
    k0,k1=D.path(D.F[i-1][1]),D.path(D.F[i][1]); n0,n1=([int(z) for z in N['names'][j]] for j in (i-1,i))
    PRE=[]
    for q in (a,b):  # each on its own path, moved by the little it takes to put both in the one place
        j=n0.index(q); E=np.linspace(0,2*np.pi,40001); P=k0['a'] if 0 else D.at({z:v[j:j+1] for z,v in k0.items() if z!='col'},E[None])[0]*AU; m=np.argmin(np.linalg.norm(P-X,axis=1)); d=P[(m+1)%40000]-P[m-1]; PRE.append(Path(X,d/np.linalg.norm(d)*np.sqrt(GM*(2/np.linalg.norm(X)-1/(k0['A'][j]*AU)))))
    m1,m2=r[1],r[2]; com=(m1*PRE[0].v+m2*PRE[1].v)/(m1+m2); COM=Path(X,com)
    rows=[list(map(float,l.split()[1:])) for l in open(f'{f.DATA}/long/{RUN}_24.txt') if l.startswith('PIECE')]; PM=np.array([z[0] for z in rows])/EARTH; pp=np.array([z[1:4] for z in rows]); pv=np.array([z[4:7] for z in rows]); w=PM/PM.sum(); pp-=w@pp; pv-=w@pv
    V.STEP=HR/RATE; V.MASS['h201']=m1+m2; best=None
    want=[k1['A'][n1.index(q)] for q in (a,b)]; wv=N['hits'][K][3]['v']; u=np.cross(wv,[0,0,1.])/np.linalg.norm(wv); u/=np.linalg.norm(u); z=np.cross(wv/np.linalg.norm(wv),u)
    out=X/np.linalg.norm(X); ac=np.cross(out,[0,0,1.]); ac/=np.linalg.norm(ac); up=np.cross(ac,out); BAS=(ac,up,out); B=np.stack([ac,up,-out])
    for h in np.radians(np.arange(0,360,10)):
        V.SIDE['h201']=np.cos(h)*u+np.sin(h)*z; V.VIEW.clear(); T,COL,LI=V.view('h201',F,s); R=B.T@T; pa=[Path(X,com+R@v) for v in pv]; c=sum(abs(np.log(p.a/AU/q)) for p,q in zip(pa,want))
        if best is None or c<best[0]: best=c,h,R,pa,T
    c,h,R,POST,T=best; ROT=R
    V.SIDE['h201']=np.cos(h)*u+np.sin(h)*z; V.VIEW.clear(); T,COL,LI=V.view('h201',F,s)
    F[:,:,:3]=F[:,:,:3]@R.T; PR=pp@R.T; MV=pv@R.T
    # which bits make each of the two big pieces at the end, and so where each is all along
    TR=[]
    for q in (0,1): near=np.linalg.norm(F[-1,:,:3]-PR[q],axis=1)<6e6; TR.append(np.median(F[:,near,:3],1))
    TR=np.stack(TR,1); sep=lambda j: np.linalg.norm(F[j,s,:3].mean(0)-F[j,~s,:3].mean(0)); touch=np.ptp(F[0,s,0])/2+np.ptp(F[0,~s,0])/2
    TC=next(j for j in range(80) if sep(j)<touch*1.01)/RATE
    end=(len(F)/RATE-TC)*HR; E=COM.ecc(end); o=COM.at(E); ov=(COM.at(COM.ecc(end+5))-COM.at(COM.ecc(end-5)))/10; POST=[Path(o+p,ov+v,end) for p,v in zip(PR,MV)]
    REL0=[F[0,q,:3].mean(0) for q in (s,~s)]; CL=s
    DUST=[D.at({z:v[j:j+1] for z,v in k0.items() if z!='col'},D.RING[None])[0]*AU for j,q in enumerate(n0) if q not in (1,a,b)]; BLUE=[D.at({z:v[j:j+1] for z,v in k0.items() if z!='col'},np.linspace(0,2*np.pi,721)[None])[0]*AU for j,q in enumerate(n0) if q==1][0]
    V.VIEW.clear()  # the film shows this hit from another run as well
    return dict(side=np.degrees(h),off=c,TC=TC,want=want,got=[(round(p.a/AU,3),round(p.e,2),round(float(m),4)) for p,m in zip(POST,PM)],save=[(round(float(k1['A'][n1.index(q)]),3),round(float(k1['e'][n1.index(q)]),2),round(float(k1['m'][n1.index(q)]),4)) for q in [a,b]+[q for q in n1 if q not in n0]],pre=[(round(p.a/AU,3),round(p.e,2)) for p in PRE])
def draw(cv,t,say=True):
    th,wide,go=cam(t); cv.clear(D.BG if 0 else 0xff07080b); ac,up,out=BAS; far=sm((np.log10(wide)-8.3)/2.6); ph=np.radians(64)*far
    U=up*np.cos(ph)+out*np.sin(ph); T=-out*np.cos(ph)+up*np.sin(ph); Rc=np.stack([ac,U,T]); sim=th+TC; s=th*HR
    o=COM.at(COM.ecc(s)); k=np.clip(sim*RATE,0,len(F)-1.001); j=int(k); g=k-j
    if sim<=0: rel=[p.at(p.ecc(s))-o for p in PRE]; fix=[REL0[q]-(PRE[q].at(PRE[q].ecc(-TC*HR))-COM.at(COM.ecc(-TC*HR))) for q in (0,1)]; rel=[x+y*np.exp((sim)/.8) for x,y in zip(rel,fix)]; focus=np.zeros(3)
    else: focus=(TR[j]*(1-g)+TR[j+1]*g)[0]*go if sim<len(F)/RATE-.05 else (TR[-1,0]+(TR[-1,0]-TR[-5,0])/4*(sim*RATE-len(F)+1))*go
    cen=(o+focus)*(1-min(1,wide/6.4e11)**1.0)+np.array([0,0,0.])
    see=lambda p:(lambda q:np.stack([W/2+q[...,0]*W/wide,H/2-20*far-q[...,1]*W/wide],-1))((np.asarray(p)-cen)@Rc.T)
    def line(p,c,w,al):
        if al<.01: return
        q=see(p); ok=np.abs(q).max(-1)<3e4; pen=D.paint(c,Style=skia.Paint.kStroke_Style,StrokeWidth=w); pen.setAlphaf(float(al)); path=skia.Path(); pen_down=False
        for (x,y),z in zip(q,ok):
            if not z: pen_down=False; continue
            path.lineTo(float(x),float(y)) if pen_down else path.moveTo(float(x),float(y)); pen_down=True
        cv.drawPath(path,pen)
    near=1-sm((np.log10(wide)-8.75)/.5)
    if near>.01:
        if sim<=0: b=F[0].copy(); b[CL,:3]+=rel[0]-REL0[0]; b[~CL,:3]+=rel[1]-REL0[1]
        elif sim<len(F)/RATE-.05: b=C.moment(F,k).copy()
        else: b=F[-1].copy(); b[:,:3]+=(F[-1,:,:3]-F[-5,:,:3])/4*(sim*RATE-len(F)+1)
        b[:,:3]=(b[:,:3]-(cen-o))@Rc.T; n=round(W*HI/1080); im=C.draw(b,n,wide,0,high=HI,rock=COL,light=LI); f.put(cv,im*near+(1-near)*np.array([7,8,11])/255,0,0,W,H)
    if far>.3:
        for p in DUST: line(p,0xff8f8b82,1,.13*(far-.3)/.7)
    line(BLUE,0xff3987e5,4,.9*far)
    on=sm((t-17.5)/2.5)
    if t<10.5:
        for q in (0,1): line(PRE[q].line(s),PAL[q],3,(.75 if wide>1e8 else .75)*(1-sm((t-9.3)/.8)))
    for q,p in enumerate(POST): line(p.line(s),PAL[q],3.2 if q<2 else 2.2,on*(.55+.4*far))
    c=see(np.zeros(3))
    if far>.2 and abs(c).max()<4e3:
        cv.save(); cv.translate(float(c[0]),float(c[1])); pn=skia.Paint(AntiAlias=True,Shader=skia.GradientShader.MakeRadial((0,0),46,[0xffffffff,0xffffe3a8,0x66ffb44a,0x00ff9020],[0,.16,.34,1])); cv.drawCircle(0,0,46,pn); cv.restore()
    dot=sm((np.log10(wide)-8.5)/.6)
    if dot>.01:
        P=[see(o+x) for x in rel] if sim<=0 else [see(p.at(p.ecc(s))) for p in POST]
        for q,x in enumerate(P): pn=D.paint(PAL[q]); pn.setAlphaf(float(dot)); cv.drawCircle(float(x[0]),float(x[1]),float(12 if q<2 else 7),pn)
    v=far if far>.5 and wide>2.5e11 else 0
    x=see(X); v=v*sm((x[1]-60)/60) if v>.5 else v
    if v>.5: pn=D.paint(D.INK,Style=skia.Paint.kStroke_Style,StrokeWidth=3); pn.setAlphaf(float((v-.5)*2)); cv.drawCircle(float(x[0]),float(x[1]),26,pn); D.text(cv,'where they hit' if th>0 else 'where they will hit',float(x[0])+40,float(x[1])-16,24,'s',D.DIM,alpha=float((v-.5)*2),edge=6)
    D.text(cv,'year 16,592,000',60,82,46,'mb',edge=8); D.text(cv,'collision 202: 0.05 and 0.05 Earths, 9.8 km/s',60,118,21,'m',D.DIM,edge=6); D.text(cv,'run again in more detail, false colours',60,148,21,'m',D.DIM,edge=6)
    if th>12:
        for y,l in ((178,'loose debris gathered into a few rocks'),(208,'side of the hit chosen to fit')): D.text(cv,l,60,y,21,'m',D.DIM,edge=6,alpha=sm((th-12)/20))
    A=abs(th); q=f'{A/24:.0f} days' if A>=47 else f'{A:.0f} hours' if A>=1.5 else '1 hour' if A>=.7 else ''; D.text(cv,(q+(' before' if th<0 else ' later')) if q else 'they meet' if th<.05 else 'the first hour',1860,82,34,'mb',right=True,edge=8)
    for a,e,w in SAY if say else ():
        v=sm((t-a)/.35)*sm((e-t)/.35)
        if v>.01:
            L=w.split('\n')
            for y,l in enumerate(L): D.text(cv,l,960,(970 if len(L)>1 else 994)+50*y,40,'sb',mid=True,edge=10,alpha=float(v))
    v=sm(t/.6)*sm((LONG-t)/.8)
    if v<1: p=D.paint(0xff000000); p.setAlphaf(float(1-v)); cv.drawRect(skia.Rect.MakeWH(W,H),p)
def frame(j): s=skia.Surface(round(W*HI/1080),HI); cv=s.getCanvas(); cv.scale(HI/1080,HI/1080); draw(cv,j/30); return s.makeImageSnapshot()
def piece(r):
    o=f'{OUTF}.{r[0]}.mp4'; p=subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','bgra','-s',f'{round(W*HI/1080)}x{HI}','-r','30','-i','-','-c:v','libx264','-threads','1','-crf','19','-pix_fmt','yuv420p',o],stdin=subprocess.PIPE)
    for j in range(*r): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); p.wait(); return o
if __name__=='__main__':
    HI=int(sys.argv[2]) if len(sys.argv)>2 else 720; OUTF=sys.argv[1]; ST=sys.argv[3] if len(sys.argv)>3 else ''; sys.argv=['x','.','x']
    if ST:
        for k,v in start().items(): print(k,v)
        L=ST.split(','); s=skia.Surface(3840,540*((len(L)+3)//4)); cv=s.getCanvas()
        for y,t in enumerate(map(float,L)): print(t,['%.3g'%z for z in cam(t)],end=' '); cv.drawImageRect(frame(round(t*30)),skia.Rect.MakeXYWH(y%4*960,y//4*540,960,540))
        s.makeImageSnapshot().save(OUTF+'.png',skia.kPNG)
    else:
        n=LONG*30
        with Pool(3,start) as p: L=p.map(piece,[(q,min(n,q+42)) for q in range(0,n,42)],1)
        open(OUTF+'.txt','w').write(''.join(f"file '{os.path.abspath(q)}'\n" for q in L)); subprocess.run(['ffmpeg','-v','error','-y','-f','concat','-safe','0','-i',OUTF+'.txt','-c','copy','-movflags','+faststart',OUTF],check=True)
        for q in L+[OUTF+'.txt']: os.remove(q)
