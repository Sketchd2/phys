# A hit that leaves more rocks than it found, followed for twelve hours: collision 202 of
# disc 10. The two tear each other open and their own weight draws each back together; then
# the paths round the star, before and after, from the long run. Run long first:
#   MASS1=.05465 MASS2=.05062 SPEED=9822 ANGLE=24.3 COUNT=3000 HOURS=12 FRAMES=480 FROM=2 OUT=long/p201.bin planet_hit
# The two big ones form in the run again as in the record (0.300 and 0.275 of the mass, still
# gathering, against 0.348 and 0.308). The five small ones are the disc's own gathering of loose debris into
# a few rocks by the way it flew (planet_hit.rs, `pieces`), which is a rule and not a law.
#   python3 disc10_reform.py OUT [HIGH] [stills: 1,2,3]     from the folder with the data
import sys; HI=int(sys.argv[2]) if len(sys.argv)>2 else 720; OUTF=sys.argv[1]; ST=sys.argv[3] if len(sys.argv)>3 else ''
sys.argv=['x','.','x']
import disc10_film as f, disc10 as D, closeup as C, disc10_look as V, numpy as np, skia, subprocess
from multiprocessing import Pool
K=201; BIN='long/p201.bin'; RATE=40; LONG=31; sm=D.smooth; W,H=1920,1080; PAL=[0xff9fb8ae,0xffd0b060,0xffe76f51,0xffffd166,0xfff7b7a3,0xffd98fb0,0xffb8c480]
def start():
    global F,TR,COL,LI,P0,P1,ids,a,b,X,i,w1
    f.start(); F=C.read(BIN); w=F[0,:,7]; s=w==1; G=F[-1]; p=G[:,:3]; h=G[0,3]/.62*1.95; g=np.full(len(p),-1); near=((p[:,None]-p[None])**2).sum(-1)<h*h; n=0; sz=[]
    for i0 in range(len(p)):
        if g[i0]>=0: continue
        st=[i0]; g[i0]=n; c=0
        while st:
            q=st.pop(); c+=1
            for z in np.flatnonzero(near[q]):
                if g[z]<0: g[z]=n; st.append(z)
        sz.append(c); n+=1
    o=np.argsort(sz)[::-1][:2]; m=[g==z for z in o]; TR=np.stack([np.median(F[:,q,:3],1) for q in m],1); TR[:,0]=np.median(F[:,m[0],:3],1)
    V.STEP=3600/RATE; V.MASS['h201']=sum(f.ROWS[K][1:3]); V.VIEW.clear(); T,COL,LI=V.view('h201',F,s); F[:,:,:3]=F[:,:,:3]@T.T; TR=TR@T.T
    N=V.N; i=int(np.searchsorted(D.Y,f.ROWS[K][0])); a,b=(int(q) for q in N['hits'][K][1:3]); old=set(map(int,N['names'][i-1])); ids=[a,b]+[int(q) for q in N['names'][i] if int(q) not in old]; X=N['hits'][K][3]['x']
def km(x): return float(x)/1e3
def draw(cv,t):
    cv.clear(0xff000000)
    if t<18.5:
        u=np.interp(t,[0,2.2,4.6,9.6],[0,.2,.95,4.2]) if t<9.6 else 3.4+(12-3.4)*((t-9.6)/8.9)**1.2
        k=u*RATE; B=C.moment(F,k).copy(); q=min(int(k),len(F)-2); c=TR[q]+(TR[q+1]-TR[q])*(k-q); sep=np.linalg.norm(c[0]-c[1])
        if t<9.6: mid=c.mean(0); wide=max(2.9*6.3e6,1.75*sep)
        else: mid=c[0]; wide=2.9*6.3e6
        B[:,:3]-=mid; n=round(W*HI/1080); im=C.draw(B,n,wide*1.5,0,high=HI,rock=COL,light=LI); f.put(cv,im,0,0,W,H)
        D.text(cv,'year 16,592,000',60,82,46,'mb',edge=8); D.text(cv,f'collision 202: 0.05 and 0.05 Earths, 9.8 km/s',60,118,21,'m',D.DIM,edge=6); D.text(cv,'run again in more detail, false colours',60,148,21,'m',D.DIM,edge=6)
        D.text(cv,f'{max(0,u-.25):.0f} hours later' if u>=1.2 else 'the first hour',1860,82,34,'mb',right=True,edge=8)
        v=sm(t/.5)*(sm(abs(t-9.6)/.5))*sm((18.5-t)/.6)
        if v<1: p=D.paint(0xff000000); p.setAlphaf(float(1-v)); cv.drawRect(skia.Rect.MakeWH(W,H),p)
    else:
        q=t-18.5; cv.clear(D.BG); cx,cy,S=700,500,330; see=lambda p:np.stack([cx+S*p[...,0],cy-S*.9*p[...,1]],-1)
        D.text(cv,'Re: Creation · real engine output',60,60,21,'m',D.DIM); D.text(cv,'false colours; loose debris gathered into a few rocks',60,88,21,'m',D.DIM); D.text(cv,'year 16,595,000' if q>3 else 'year 16,590,000',1330,82,46,'mb')
        af=sm((q-3)/1.2)
        for j,who,al in ((i-1,ids[:2],1-.999*af),(i,ids,af)):
            if al<.01: continue
            k=D.path(D.F[j][1]); n=[int(z) for z in V.N['names'][j]]; P=see(D.at(k,np.broadcast_to(D.RING,(len(n),97))))
            def ln(z,c,w,o,part=1.):
                p=D.paint(c,Style=skia.Paint.kStroke_Style,StrokeWidth=w); p.setAlphaf(float(o)); g=skia.Path(); g.addPoly([skia.Point(float(x),float(y)) for x,y in P[n.index(z)][:-1]],True); cv.drawPath(g,p)
            for z in n:
                if z not in who and z!=1: ln(z,0xff8f8b82,1,.10*al)
            ln(1,0xff3987e5,4.5,.9*al)
            for y,z in enumerate(who): ln(z,PAL[y],3.4 if y<2 else 2.4,al*(1 if y<2 else sm((q-3.6-.35*y)/.6)))
        cv.drawCircle(cx,cy,46,skia.Paint(AntiAlias=True,Shader=skia.GradientShader.MakeRadial((cx,cy),46,[0xffffffff,0xffffe3a8,0x66ffb44a,0x00ff9020],[0,.16,.34,1])))
        c=see(X); p=D.paint(D.INK,Style=skia.Paint.kStroke_Style,StrokeWidth=3.5); cv.drawCircle(float(c[0]),float(c[1]),24+3*np.sin(t*4),p); D.text(cv,'where they hit',float(c[0])+38,float(c[1])-20,24,'s',D.DIM)
        for y,(z,l) in enumerate(((PAL[0],'0.04 Earths'),(PAL[1],'0.03 Earths'))):
            p=D.paint(z); p.setAlphaf(float(af)); cv.drawCircle(1380,330+120*y,30,p); D.text(cv,l,1440,342+120*y,32,'sb',alpha=af)
        for y in range(5): p=D.paint(PAL[2+y]); p.setAlphaf(float(sm((q-3.6-.35*(y+2))/.6))); cv.drawCircle(1372+62*y,570,15,p)
        D.text(cv,'and five small ones',1352,640,32,'sb',alpha=sm((q-5)/.8)); D.text(cv,'the blue world’s path is in blue',1352,720,24,'s',D.DIM)
        v=sm(q/.6)*sm((LONG-t)/.8)
        if v<1: p=D.paint(0xff000000); p.setAlphaf(float(1-v)); cv.drawRect(skia.Rect.MakeWH(W,H),p)
    for s,e,w in ((.4,4.6,'Sometimes, two rocks become many.'),(5,9.3,'These two tear each other open.'),(10.2,14,'But each one’s own gravity\npulls it back together.'),(14.3,18,'And what got away goes off on its own.'),(19,21.6,'Two paths.'),(22,25.6,'Now there are seven.'),(26,30.4,'Three of the small ones will end up hitting the blue world.')):
        v=sm((t-s)/.35)*sm((e-t)/.35)
        if v>.01:
            L=w.split('\n')
            for z,l in enumerate(L): D.text(cv,l,960,(970 if len(L)>1 else 994)+50*z,40,'sb',mid=True,edge=10,alpha=float(v))
def frame(j): s=skia.Surface(round(W*HI/1080),HI); cv=s.getCanvas(); cv.scale(HI/1080,HI/1080); draw(cv,j/30); return s.makeImageSnapshot()
def piece(r):
    o=f'{OUTF}.{r[0]}.mp4'; p=subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','bgra','-s',f'{round(W*HI/1080)}x{HI}','-r','30','-i','-','-c:v','libx264','-threads','1','-crf','19','-pix_fmt','yuv420p',o],stdin=subprocess.PIPE)
    for j in range(*r): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); p.wait(); return o
if __name__=='__main__':
    if ST:
        start()
        k=D.path(D.F[i][1]); n=[int(z) for z in V.N['names'][i]]
        for z in ids:
            P=D.at(k,np.broadcast_to(np.linspace(0,6.283,2000),(len(n),2000)))[n.index(z)]; print(z,'mass %.4f'%k['m'][n.index(z)],'passes %.3f AU from the place'%np.linalg.norm(P-X,axis=1).min())
        s=skia.Surface(1920*2//1,1080*2); cv=s.getCanvas()
        for y,t in enumerate(map(float,ST.split(','))): cv.drawImageRect(frame(int(t*30)),skia.Rect.MakeXYWH(y%4*960,y//4*540,960,540))
        s.makeImageSnapshot().save('s1.png',skia.kPNG)
    else:
        n=LONG*30
        with Pool(4,start) as p: L=p.map(piece,[(q,min(n,q+60)) for q in range(0,n,60)],1)
        open(OUTF+'.txt','w').write(''.join(f"file '{__import__('os').path.abspath(q)}'\n" for q in L)); subprocess.run(['ffmpeg','-v','error','-y','-f','concat','-safe','0','-i',OUTF+'.txt','-c','copy','-movflags','+faststart',OUTF],check=True)
        for q in L+[OUTF+'.txt']: __import__('os').remove(q)
