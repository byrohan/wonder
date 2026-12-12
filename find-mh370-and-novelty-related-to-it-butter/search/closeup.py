"""Numerical diagnostics on the published inset figures, no image redistribution."""
from .phr import *
from scipy.ndimage import gaussian_filter,label
from scipy.signal import fftconvolve,find_peaks
def panels():
    tab=objects()
    with doc()as pdf:
        idx=0
        for page in range(26,52):
            for j,a in enumerate(pdf[page-1].get_images()):
                if (page,j) in [(26,0),(30,1),(35,0),(39,1)]:continue
                rgb=np.asarray(Image.open(BytesIO(pdf.extract_image(a[0])['image'])).convert('RGB'))
                row=tab.iloc[idx]
                yield int(row.scene),int(row.point),page,j,rgb
                idx+=1
        assert idx==70
def getbox(id,img):
    r,g,b=img.astype(int).transpose(2,0,1)
    pair=(r-np.maximum(g,b))
    # JPEG and other encodings. Locate enclosing lines, confirm by inspection.
    mask=(pair>42)&(r>90)&(g<170)&(b<170)
    w=img.shape[1]
    mask[:,:int(.30*w)]=0
    mask[:,int(.70*w):]=0
    best=-1;box=None
    for a in [mask,mask.T]:
        score=a.sum(0)
        # Only use coordinates with substantial red support
        xx=find_peaks(score,height=6,distance=4)[0]
        if len(xx)<2:continue
        for i in range(len(xx)):
            for u,v in zip([xx[i]]*len(xx[i+1:]),xx[i+1:]):
                if not 32<=v-u<=130:continue
                segment=a[:,u:v+1]
                yy=find_peaks(segment.sum(1),height=4,distance=4)[0]
                for k,s in enumerate(yy):
                    for t in yy[k+1:]:
                        if not 30<=t-s<=130:continue
                        if abs((t-s)-(v-u))>20:continue
                        sub=segment[s:t+1]
                        edges=np.array([sub[0].mean(),sub[-1].mean(),sub[:,0].mean(),sub[:,-1].mean()])
                        val=edges.mean()*.6+.4*edges.min()
                        if val>best:
                            best=val
                            box=(u,s,v,t) if a is mask else (s,u,t,v)
    if box is None:return np.zeros(4,int),0.
    return np.array(box),best
def main():
    out=[]
    for s,p,page,j,img in panels():
        box,score=getbox((s,p),img)
        x,y,u,v=box
        out.append(dict(scene=s,point=p,page=page,order=j,w=img.shape[1],h=img.shape[0],x=x,y=y,u=u,v=v,dx=u-x,dy=v-y,quality=score))
    a=pd.DataFrame(out)
    a.to_csv(D/'boxes.csv',index=False,float_format='%.5f')
    print(a.round(2).to_string(index=False))
if __name__=='__main__':main()
