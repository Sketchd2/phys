from PIL import Image, ImageDraw, ImageFont
import os
W,H,F=640,360,24
OFF=30
I='/usr/share/fonts/opentype/inter/'
big=ImageFont.truetype(I+'Inter-SemiBold.otf',21); sm=ImageFont.truetype(I+'Inter-Regular.otf',11)
A=sorted(os.listdir('seqP')); R=sorted(os.listdir('seqH'))
RT=[int(x[:-4]) for x in R]
rock=[a for a in A if int(a[:-4])<=4500]; ball=[a for a in A if int(a[:-4])>4500]
import bisect
def smooth(x): x=max(0,min(1,x)); return x*x*(3-2*x)
def view(path,z):
    im0=Image.open(path).convert('RGB'); im=Image.new('RGB',(1880,1320),im0.getpixel((2,2))); im.paste(im0,(300,300)); w,h=1280/z,720/z
    return im.resize((W,H),Image.LANCZOS,box=(300+(1280-w)/2,300+(720-h)/2+OFF*2/z,300+(1280+w)/2,300+(720+h)/2+OFF*2/z))
sw=int(os.environ['SWAP'])   # last instant before the version 1 swap
rock=[x for x in A if int(x[:-4])<=sw]; ball=[x for x in A if int(x[:-4])>sw]
# Whole pictures only, one, two or three taken at a time, so motion is even.
plan=[]
for k in range(12): plan.append((1,rock[0],1.05))
r=rock[::2]
for k,x in enumerate(r): plan.append((1,x,1.05+0.7*smooth(k/len(r))))
t1=len(plan)/F
for k in range(80): plan.append((1,ball[0],1.75))
t2=len(plan)/F
for k in range(24): plan.append((2,R[0],1.0))
seq=[x for x in R if int(x[:-4])<4500][::2]+[x for x in R if 4500<=int(x[:-4])<6900]+[x for x in R if int(x[:-4])>=6900][::3]
at=lambda sec: t2+1+next(i for i,x in enumerate(seq) if int(x[:-4])>=sec)/F
for x in seq: plan.append((2,x,1.0+0.45*smooth((int(x[:-4])-600)/4000)))
for k in range(36): plan.append((2,seq[-1],1.45))
end=len(plan)/F
S=[(0.2,4.2,'My engine’s first try at making a planet:\n256 rocks and gravity.'),(4.6,t1-.2,'It looks good, but the rocks\nare passing through each other.'),(t1,t2-.2,'Then it swaps the whole pile\nfor a finished ball. One step.'),
(t2+.3,t2+3.4,'Second try: 32,768 rocks,\nalready gathered in one place.'),(t2+3.6,t2+7.2,'Real planets take millions\nof years to get this far.'),(t2+7.4,at(4700),'Now they push back when they hit.'),(at(4800),at(5700),'...and the crash heats them\nuntil they glow.'),(at(5800),at(7000),'Some splash back out.\nGravity pulls most of them in again.'),
(at(7200),at(10800),'Nothing tells it to be round.\nIts own weight does that.'),(at(11200),end-.4,'Next: a real surface,\nthen water and air.')]
print('end',end,[(round(a,1),round(b,1)) for a,b,_ in S])
def base(t):
    v,x,z=plan[min(int(round(t*F)),len(plan)-1)]
    return view(('seqP/' if v==1 else 'seqH/')+x,z),int(x[:-4])
for n in range(len(plan)):
    t=n/F; im,sec=base(t)
    d=ImageDraw.Draw(im)
    if sec is not None: d.text((14,12),('Version 1 · 256 rocks · ' if t<t2 else 'Version 2 (experimental) · 32,768 rocks · ')+f'{sec//3600} h {sec%3600//60:02d} min',font=sm,fill=(170,175,185))
    else: d.text((14,12),'A separate world, given water and air',font=sm,fill=(170,175,185))
    d.text((W-14,12),'phys · real engine output',font=sm,fill=(170,175,185),anchor='ra')
    if t>at(11200): d.text((W-14,26),'made with AI help',font=sm,fill=(170,175,185),anchor='ra')
    for a,b,s in S:
        if a<=t<b:
            q=int(255*min(1,(t-a)/.25,(b-t)/.25)); o=Image.new('RGBA',(W,H)); 
            ImageDraw.Draw(o).multiline_text((W/2,H-22),s,font=big,fill=(255,255,255,q),anchor='md',align='center',spacing=5,stroke_width=3,stroke_fill=(0,0,0,q))
            im=Image.alpha_composite(im.convert('RGBA'),o).convert('RGB')
    if t>end-.5: im=Image.blend(im,Image.new('RGB',(W,H)),(t-end+.5)/.5)
    im.save(f'cut4/{n:05}.png',compress_level=1)
