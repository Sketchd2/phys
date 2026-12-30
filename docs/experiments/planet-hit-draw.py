import struct,sys,numpy as np
from PIL import Image,ImageDraw
def load(f):
    d=open(f,'rb').read();o=0;out=[]
    while o+8<=len(d):
        t,n=struct.unpack_from('<fI',d,o);o+=8
        if o+n*32>len(d):break
        out.append((t,np.frombuffer(d,'<f4',n*8,o).reshape(n,8)));o+=n*32
    return out
def glow(T):
    x=np.clip((T-700)/2000,0,1)[:,None]
    return np.array([255,70,10])*x+np.array([0,150,90])*x**2
def frame(a,span,w=420,h=420):
    im=np.zeros((h,w,3),np.float32)+8;z=np.full((h,w),-1e30)
    s=w/span; L=np.array([.5,-.55,.67])
    base=np.where(a[:,7:8]<1.5,np.array([[172,150,128]]),np.array([[112,138,165]]))
    hot=glow(a[:,4])
    r=a[:,3]*1.25
    for i in range(len(a)):
        x,y=w/2+a[i,0]*s,h/2-a[i,1]*s;R=max(r[i]*s,1.5)
        x0,x1,y0,y1=int(max(x-R,0)),int(min(x+R+1,w)),int(max(y-R,0)),int(min(y+R+1,h))
        if x0>=x1 or y0>=y1:continue
        X,Y=np.meshgrid(np.arange(x0,x1)+.5,np.arange(y0,y1)+.5)
        dx,dy=(X-x)/R,(Y-y)/R;q=1-dx*dx-dy*dy;ok=q>0
        nz=np.sqrt(np.maximum(q,0));d=a[i,2]*s+nz*R
        ok&=d>z[y0:y1,x0:x1]
        lit=np.clip(dx*L[0]+dy*L[1]+nz*L[2],0,1)*.9+.1
        c=base[i]*lit[...,None]+hot[i]
        im[y0:y1,x0:x1][ok]=c[ok];z[y0:y1,x0:x1][ok]=d[ok]
    return Image.fromarray(np.clip(im,0,255).astype('u1'))
if __name__=='__main__':
    out=sys.argv[1];rows=sys.argv[2:]
    W=5;sheet=Image.new('RGB',(W*424,len(rows)*448));g=ImageDraw.Draw(sheet)
    for k,row in enumerate(rows):
        f,name,span=row.split('|');fr=load(f)
        for c in range(W):
            t,a=fr[int(c*(len(fr)-1)/(W-1))]
            sheet.paste(frame(a,float(span)*1e3),(c*424,k*448+24));g.text((c*424+6,k*448+6),f"{name}   {t/60:.0f} min",fill=(230,230,230))
    sheet.save(out)
