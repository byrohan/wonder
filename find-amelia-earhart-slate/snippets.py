"""Local-only contact sheets. Coordinates are raster indices (row, column)."""
import numpy as np
import cv2
from contacts import NAMES,CACHE
from waitt import inventory,ordered


def scores(count,mode):
    idx=NAMES.index(mode)
    rows=[]
    for q in ordered()[:count]:
        with np.load(CACHE/f'{q}.npz') as f:a=f['items']
        good=a[:,3]>0
        x=a[good,4+5*idx:9+5*idx]
        rows.append(np.c_[np.full(len(x),q),x])
    z=np.vstack(rows)
    return z[np.argsort(-z[:,3])]


def separate(cand,n=16,gap=100):
    tiles=inventory()
    take=[]; pos=[]
    for i,row in enumerate(cand):
        p=tiles[int(row[0])].locate(*row[1:3])
        if all(np.linalg.norm(np.subtract(p,h))>gap for h in pos):
            take.append(i)
            pos.append(p)
            if len(take)==n:break
    return cand[take]


def cut(x,r,c,h):
    z=x[max(0,r-h):r+h,max(0,c-h):c+h]
    a=np.full((2*h,2*h),255,'uint8')
    u,v=max(0,h-r),max(0,h-c)
    a[u:u+len(z),v:v+z.shape[1]]=z
    return a


def sheet(top,h=64,columns=4,scale=2):
    tile=inventory()
    w=h*2*scale
    k=(len(top)+columns-1)//columns
    out=np.full((k*(w+23),columns*(w+4)),35,'uint8')
    for q in np.unique(top[:,0]):
        image=tile[int(q)].read()
        for idx in np.flatnonzero(top[:,0]==q):
            _,r,c,t,*rest=top[idx]
            i,j=divmod(idx,columns)
            i*=w+23;j*=w+4
            a=cut(image,int(r),int(c),h)
            out[i:i+w,j:j+w]=cv2.resize(a,(w,w),interpolation=cv2.INTER_NEAREST)
            cv2.putText(out,f'{idx+1}. {int(q)}  {int(r)},{int(c)}  {t:.1f}',
                        (j+1,i+w+15),cv2.FONT_HERSHEY_SIMPLEX,.42,240,1,cv2.LINE_AA)
        del image
    return out


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=7)
    p.add_argument('--mode',choices=NAMES,default='contrast')
    p.add_argument('--top',type=int,default=16)
    p.add_argument('--patch',type=int,default=64)
    a=p.parse_args()
    table=scores(a.count,a.mode)
    top=separate(table,a.top)
    print(top)
    print('quantiles',np.percentile(table[:,3],[50,90,99,99.9,99.99,100]))
    cv2.imwrite(str(CACHE/f'{a.mode}_{a.count}.png'),sheet(top,a.patch))
