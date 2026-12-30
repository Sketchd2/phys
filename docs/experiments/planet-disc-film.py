"""Film a disc run, slowing down for chosen hits (needs Pillow, numpy, ffmpeg, the Inter font).

python3 planet-disc-film.py RUN KEY,KEY,... OUT.mp4            (or OUT.png and seconds, for stills)
RUN: path of RUN.bin and RUN.csv, from planet_disc's OUT and HITS. KEY: line of
RUN.csv, from 0, or p and a line of RUN.pass (PASSES) for a near miss, whose
footage also takes ANGLE=90 NEAR=<its closest> FROM=<2.5 times that>. FOOTAGE (a folder, default "."): RUN_KEY.bin from planet_hit
with that line's MASS1 MASS2 SPEED ANGLE; captions_RUN.py (S_: from, to, text in
seconds; `seg` and `end` are given); limits_RUN.py if wanted (LIM, WIDE).
"""
import sys,os,struct,subprocess,numpy as np
FOOT=os.environ.get('FOOTAGE','.')
from PIL import Image,ImageDraw,ImageFont
import importlib.util
_s=importlib.util.spec_from_file_location('draw',os.path.join(os.path.dirname(os.path.abspath(__file__)),'planet-hit-draw.py'));draw=importlib.util.module_from_spec(_s);_s.loader.exec_module(draw)
run,names,out=sys.argv[1],sys.argv[2].split(','),sys.argv[3]
stills=[float(x) for x in sys.argv[4:]]
W,H,F=640,360,24;I='/usr/share/fonts/opentype/inter/'
big=ImageFont.truetype(I+'Inter-SemiBold.otf',21);sm=ImageFont.truetype(I+'Inter-Regular.otf',11);mid=ImageFont.truetype(I+'Inter-SemiBold.otf',16)
G=6.674e-11;MS=1.989e30;AU=1.496e11;YR=3.156e7;GM=G*MS
def load(p):
    b=open(p,'rb').read();o=0;r=[]
    while o+8<=len(b):
        t,n=struct.unpack_from('<fI',b,o);o+=8
        if o+28*n>len(b):break
        r.append((t,np.frombuffer(b,'<f4',7*n,o).reshape(n,7).astype(float)));o+=28*n
    return r
FR=load(run+'.bin');TT=np.array([t for t,_ in FR])
C=np.array([[float(x) for x in l.split(',')] for l in open(run+'.csv') if l.count(',')==10])
# A near miss is a hit that did not touch: its row follows the hits'.
keys=[];near=set()
for k in names:
    if k[0]=='p':
        x=[float(v) for v in open(run+'.pass').read().split('\n')[int(k[1:])].split(',')];near.add(len(C));keys.append(len(C));C=np.vstack([C,x[:4]+[0]*7])
    else:keys.append(int(k))
name=lambda n:names[n] if names[n][0]=='p' else int(names[n])
def elements(a):
    x=a[:,:3]*AU;v=a[:,3:6];r=np.linalg.norm(x,axis=1)
    A=1/(2/r-(v**2).sum(1)/GM);h=np.cross(x,v);ev=np.cross(v,h)/GM-x/r[:,None];e=np.linalg.norm(ev,axis=1)
    P=ev/np.maximum(e,1e-12)[:,None];hh=h/np.linalg.norm(h,axis=1)[:,None];Q=np.cross(hh,P)
    b=np.sqrt(np.maximum(0,1-e*e));E=np.arctan2((x*Q).sum(1)/(A*b),(x*P).sum(1)/A+e)
    return A,e,P,Q,E
EL=[None]*len(FR)
def el(i):
    if EL[i] is None:EL[i]=elements(FR[i][1])
    return EL[i]
def place(E,A,e,P,Q):return (P*(A*(np.cos(E)-e))[:,None]+Q*(A*np.sqrt(1-e*e)*np.sin(E))[:,None])/AU
def go(i,dt):
    A,e,P,Q,E=el(i);M=E-e*np.sin(E)+np.sqrt(GM/A**3)*dt*YR;K=M.copy()
    for _ in range(12):K-=(K-e*np.sin(K)-M)/(1-e*np.cos(K))
    return place(K,A,e,P,Q)
S=2;TILT=.62;SC=H*S/2/TILT/1.45
px=lambda q:np.stack([W*S/2+q[...,0]*SC,H*S*.47-(q[...,1]*TILT+q[...,2]*.78)*SC],-1)
yy,xx=np.mgrid[0:H*S,0:W*S];rr=np.hypot(xx-W*S/2,yy-H*S*.47)
STAR=np.clip(255*np.exp(-(rr/7)**2)+90*np.exp(-rr/16),0,255)[...,None]*np.array([1,.86,.6])
TH=np.linspace(0,2*np.pi,97)
def tint(m):
    k=np.clip(np.log(m/.02)/np.log(.6/.02),0,1);return np.array([120,140,170])*(1-k)+np.array([255,190,110])*k
def disc(i,dt,dots,glow=(),rings=1.):
    im=Image.new('RGB',(W*S,H*S),(6,7,11));d=ImageDraw.Draw(im,'RGBA');a=FR[i][1];A,e,P,Q,_=el(i);m=a[:,6]
    for k in np.argsort(m):
        q=(P[k][None]*(A[k]*(np.cos(TH)-e[k]))[:,None]+Q[k][None]*(A[k]*np.sqrt(1-e[k]**2)*np.sin(TH))[:,None])/AU
        c=tuple(int(x) for x in tint(m[k]));al=int(rings*min(255,45+900*max(0,m[k]-.03)));w=max(1,int(round(1+22*max(0,m[k]-.03))))
        if k in glow:c=(255,110,60);al=255;w=max(w,3)
        d.line([tuple(p) for p in px(q)],fill=c+(al,),width=w)
    if dots>0:
        q=px(go(i,dt))
        for k in np.argsort(m):
            R=S*(1.2+6*m[k]**(1/3)*.8);d.ellipse([q[k,0]-R,q[k,1]-R,q[k,0]+R,q[k,1]+R],fill=tuple(int(x*.5+127) for x in tint(m[k]))+(int(255*dots),))
    return Image.fromarray(np.clip(np.asarray(im)+STAR,0,255).astype('u1')).resize((W,H),Image.LANCZOS)
def changed(row):
    """The rocks of a hit, in the last frame before it: by the mass they had."""
    i=max(np.searchsorted(TT,C[row,0])-1,0);m=FR[i][1][:,6];j=min(i+1,len(FR)-1);after=FR[j][1][:,6]
    b=[k for k in np.where(np.abs(m-C[row,1])<2e-5)[0]];s=[k for k in np.where(np.abs(m-C[row,2])<2e-5)[0]]
    f=lambda L:[L[0]] if len(L)==1 else []
    return i,f(b)+f(s)
smooth=lambda x:(lambda x:x*x*(3-2*x))(min(1,max(0,x)))
LIM={};WIDE={}
exec(open(FOOT+'/limits_'+os.path.basename(run)+'.py').read()) if os.path.exists(FOOT+'/limits_'+os.path.basename(run)+'.py') else None   # LIM: hours a close-up lasts; WIDE: how much wider it is
# the plan: (kind, ...) one entry a frame
plan=[];cap=[];now=lambda:len(plan)/F
for k in range(int(5.5*F)):plan.append(('turn',k/F*.17,smooth((k/F-3)/1.5)))
t0=plan[-1][1];stops=[C[k,0] for k in keys]+[TT[-1]]
span=[max(3.2,min(6.5,22*(b-a)/TT[-1])) for a,b in zip([0]+stops[:-1],stops)]
seg=[]
for n,(a,b,s) in enumerate(zip([t0]+stops[:-1],stops,span)):
    st=now();N=int(s*F)
    for k in range(N):
        x=(k+1)/N;y=x if n==0 or n==len(stops)-1 else x
        y=y-.0*x;plan.append(('fly',a+(b-a)*(1-(1-y)**1.7),0.))
    seg.append((st,now()))
    if n<len(keys):
        i,g=changed(keys[n])
        for k in range(int(.9*F)):plan.append(('flash',i,g,k))
        hs=now();fr=draw.load(f'{FOOT}/{os.path.basename(run)}_{names[n]}.bin');T=min(fr[-1][0],3600*LIM.get(name(n),99))
        N=int(6.5*F);ts=np.array([f[0] for f in fr])
        for k in range(N):plan.append(('hit',n,int(np.argmin(abs(ts-T*(k/(N-1))**1.7))),T))
        seg.append((hs,now()))
for k in range(int(4*F)):plan.append(('end',))
end=now()
exec(open(FOOT+'/captions_'+os.path.basename(run)+'.py').read())   # S_ : list of (from,to,text)
HF={};EDGE={}
def picture(n):
    p=plan[n]
    if p[0]=='turn':
        i=max(np.searchsorted(TT,p[1],'right')-1,0);im=disc(i,p[1]-TT[i],1,rings=p[2]);t=p[1];lab=f'year {t:.1f}'
    elif p[0]=='fly':
        i=max(np.searchsorted(TT,p[1],'right')-1,0);im=disc(i,0,0);t=p[1];lab=f'year {int(t):,}'
    elif p[0]=='flash':im=disc(p[1],0,0,p[2] if p[3]//4%2==0 else ());t=TT[p[1]];lab=f'year {int(C[keys[[q for q in range(len(keys)) if changed(keys[q])[0]==p[1]][0]],0]):,}'
    elif p[0]=='end':im=disc(len(FR)-1,0,1);t=TT[-1];lab=f'year {int(t):,}'
    else:
        k=p[1]
        if k not in HF:HF[k]=draw.load(f'{FOOT}/{os.path.basename(run)}_{names[k]}.bin')
        t,a=HF[k][p[2]];a=a.copy();x0=HF[k][0][1]
        rad=np.abs(x0[:,:3]).max()
        z=(1.15+.5*smooth(t/p[3]*4))*WIDE.get(name(k),1);im=draw.frame(a,2*rad*z*W/H,W,H);r=C[keys[k]]
        d=ImageDraw.Draw(im);h=(t-(HF[k][0][0] if keys[k] in near else 0))/3600;how='in' if keys[k] in near else 'after contact';d.text((14,12),f'year {int(r[0]):,} · slowed right down · {int(h)} h {int(h%1*60):02d} min {how}' if h>=0 else 'before contact',font=sm,fill=(190,195,205),stroke_width=2,stroke_fill=(8,8,9))
        d.text((W-14,12),f'phys · rehearsal · {len(a):,} pieces',font=sm,fill=(190,195,205),stroke_width=2,stroke_fill=(8,8,9),anchor='ra')
        km=10**np.floor(np.log10(rad/1e3));L=km*1e3*W/(2*rad*z*W/H);d.line([(14,H-14),(14+L,H-14)],fill=(200,200,205),width=2);d.text((14,H-30),f'{int(km):,} km',font=sm,fill=(190,195,205),stroke_width=2,stroke_fill=(8,8,9));return im
    d=ImageDraw.Draw(im);d.text((14,12),lab,font=mid,fill=(225,228,235));i=max(np.searchsorted(TT,t,'right')-1,0);m=FR[i][1][:,6]
    d.text((14,33),f'{len(m)} rocks · biggest {m.max():.2f} Earths',font=sm,fill=(170,175,185))
    d.text((W-14,12),'phys · rehearsal, low resolution',font=sm,fill=(170,175,185),anchor='ra')
    if p[0]=='end':d.text((W-14,26),'made with AI help',font=sm,fill=(170,175,185),anchor='ra')
    if p[0] in('turn','end'):d.text((W-14,H-14),'dots and star drawn far larger than life',font=sm,fill=(120,125,135),anchor='rs')
    return im
def done(n):
    im=picture(n);t=n/F
    for a,b,s in S_:
        if a<=t<b:
            q=int(255*max(0,min(1,(t-a)/.25,(b-t)/.25)));o=Image.new('RGBA',(W,H));ImageDraw.Draw(o).multiline_text((W/2,H-26),s,font=big,fill=(255,255,255,q),anchor='md',align='center',spacing=5,stroke_width=3,stroke_fill=(0,0,0,q))
            im=Image.alpha_composite(im.convert('RGBA'),o).convert('RGB')
    if t>end-.5:im=Image.blend(im,Image.new('RGB',(W,H)),min(1,(t-end+.5)/.5))
    return im
print('length',round(end,1),'segments',[(round(a,1),round(b,1)) for a,b in seg])
if stills:
    sh=Image.new('RGB',(W*3,H*((len(stills)+2)//3)))
    for k,t in enumerate(stills):sh.paste(done(min(int(t*F),len(plan)-1)),(k%3*W,k//3*H))
    sh.save(out)
else:
    from multiprocessing import Pool
    p=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r',str(F),'-i','-','-c:v','libx264','-crf','20','-pix_fmt','yuv420p','-movflags','+faststart',out],stdin=subprocess.PIPE)
    with Pool(4) as q:
        for im in q.imap(done,range(len(plan)),8):p.stdin.write(im.tobytes())
    p.stdin.close();p.wait()
