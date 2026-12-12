"""Check appearance in the Appendix without relying on a second spectral transform as evidence."""
from .closeup import *
from scipy.ndimage import maximum_filter,uniform_filter
from scipy.spatial.distance import pdist
def match(z,t):
    # normalized cross-correlation at each valid offset
    def corr(a,b):return fftconvolve(a,b[::-1,::-1],mode='valid')
    w=np.ones_like(t)/t.size
    v=np.maximum(1e-6,corr(z*z,w)-corr(z,w)**2)
    n=corr(z,(t-t.mean())/(t.std()*t.size))/np.sqrt(v)
    i,j=np.unravel_index(np.argmax(n),n.shape)
    a=n[i,j];yy,xx=np.ogrid[:len(n),:n.shape[1]]
    n[np.hypot(yy-i,xx-j)<20]=-1
    return int(i),int(j),a,n.max()
def measure(rgb,scale,smoothing=1.,central_frac=.21):
    # All calculations on the un-enlarged display between the two insets.
    # Restrict searches to a central band, keep at least 12px from cut edges.
    v=rgb.astype(float).mean(axis=2)
    h,w=v.shape
    dx,dy=round(central_frac*w),round(central_frac*h)
    y,x=np.ogrid[:h,:w];central=(abs(x-w/2)<dx)&(abs(y-h/2)<dy)
    smooth=gaussian_filter(v,scale*.019*smoothing)
    fine=smooth-gaussian_filter(smooth,scale*.18)
    i,j=np.unravel_index(np.where(central,fine,-np.inf).argmax(),fine.shape)
    r=np.hypot(y-i,x-j)/scale
    a=(r<.067);b=(r>=.095)&(r<.16);c=(r>=.18)&(r<.23)
    peak=np.mean(v[a]);sur=np.median(v[c]);dip=np.percentile(v[b],15)
    colour=rgb[...,2].astype(float)-rgb[...,0]
    # Gradient of the highlighted spot and neighbouring texture in axial convention.
    u,t=np.gradient(gaussian_filter(v,.020*scale*smoothing))
    def direction(m):
        g=(t[m]+1j*u[m]);return (g*g).sum()/max(1.e-12,np.sum(abs(g)**2))
    c1=direction(r<.145)
    c2=direction((r>.225)&(r<.48))
    return dict(row=i,col=j,peak=peak,background=sur,light=peak-sur,blue=np.mean(colour[a])-np.median(colour[c]),
            dip=sur-dip,texture=np.std(fine[(r>.225)&(r<.48)]),ax1=abs(c1),ax2=abs(c2),
            alignment=np.cos(np.angle(c1)-np.angle(c2)),proj=(c1*c2.conjugate()).real)
def main():
    boxes=pd.read_csv(D/'boxes.csv').merge(objects(),on=['scene','point'])
    assert len(boxes)==70 and boxes.quality.min()>.95
    out=[];grp={};details=[]
    for r,(s,p,page,j,im) in zip(boxes.itertuples(),panels()):
        assert (s,p)==(r.scene,r.point)and (page,j)==(r.page,r.order)
        cut=im[r.y+4:r.v-3,r.x+4:r.u-3]
        scale=(r.dx+r.dy)/2
        primary=measure(cut,scale)
        rec={**r._asdict(),**primary}
        h,w=cut.shape[:2]
        # Take available nonoverlap control crops from the same central strip.
        controls=[]
        for y in [*range(r.v+6,r.h-h+1,h),*range(r.y-h-5,-1,-h)]:
            c=im[y:y+h,r.x+4:r.u-3]
            z=measure(c,scale)
            controls.append(z)
            details.append(dict(scene=s,point=p,y0=y,**z))
        assert len(controls)>=2
        q=pd.DataFrame(controls)
        top=q.loc[q.light.idxmax()]
        for name in ['light','blue','dip','background','texture','ax1','ax2','alignment','proj']:
            rec['control_'+name]=top[name]
            rec['delta_'+name]=rec[name]-top[name]
        rec['control_n']=len(q)
        rec['strongest']=primary['light']>q.light.max()
        rec.pop('Index')
        out.append(rec)
        if s==4 and p in (2,3,4,5):
            grp[p]=(r,im.astype(float).mean(axis=2),cut.astype(float).mean(axis=2),primary)
    r0,large,_,d0=grp[2]
    good=[]
    for p,(r,v,cut,d) in grp.items():
        i,j,corr,next_best=match(large,cut)
        good.append(dict(point=p,lon=r.lon,lat=r.lat,x=j+d['col'],y=i+d['row'],corr=corr,other=next_best))
    g=pd.DataFrame(good)
    print(g.round(5).to_string(index=False))
    assert (g['corr']>.75).all()
    m=[]
    for a in g.itertuples():
        for b in g.itertuples():
            if a.point>=b.point:continue
            az,_,d=GEOD.inv(a.lon,a.lat,b.lon,b.lat)
            east,north=d*np.sin(np.deg2rad(az)),d*np.cos(np.deg2rad(az))
            m.append(dict(pair=f'{a.point}-{b.point}',metres=d,east=east,north=north,dx=b.x-a.x,dy=a.y-b.y,
                       apparent_m_px=d/np.hypot(b.x-a.x,a.y-b.y)))
    pairs=pd.DataFrame(m)
    print(pairs.round(3).to_string(index=False))
    df=pd.DataFrame(out)
    print(df.groupby(['scene','grade'])[['strongest','light','blue','dip','delta_light','delta_blue','delta_dip','alignment','delta_alignment']].mean().round(1).to_string())
    for nm,z in [('match',g),('quartet',pairs),('texture',df),('controls',pd.DataFrame(details))]:
        z.to_csv(R/f'phr_{nm}.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()
