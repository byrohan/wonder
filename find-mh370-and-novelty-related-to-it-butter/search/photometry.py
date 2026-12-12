"""Scene-context checks on the small annotated overviews of the four GA images."""
from .phr import *
from scipy.ndimage import gaussian_filter,distance_transform_edt,maximum_filter,label
from scipy.signal import fftconvolve
def coverage(k,p,m):
    # Remove maps' symbol, number and adjacent label area. Avoid white corners
    # by using an inner rectangle read from the four image boundaries.
    im=img(k);nr,nc=im.shape[:2]
    top,bottom=[(36,823),(27,772),(4,852),(30,830)][k-1]
    ok=np.zeros((nr,nc),bool)
    ok[top:bottom,7:nc-7]=True
    b=im.astype(float)
    v=np.mean(b,axis=2)
    # obscuration mask from predicted marker positions including the overlapped groups
    bad=np.zeros_like(ok)
    yy,xx=np.indices(bad.shape)
    for r in p.itertuples():
        bad|=((xx-r.calc_x)**2+(yy-r.calc_y)**2)<=48**2
    sky=np.where(ok&~bad,v,0)
    num=gaussian_filter(sky,1.5)
    den=gaussian_filter((ok&~bad).astype(float),1.5)
    level=num/np.maximum(den,.00001)
    lon,lat=p.lon.mean(),p.lat.mean()
    dx=GEOD.inv(lon,lat,lon+1/m[0,0],lat)[2]
    dy=GEOD.inv(lon,lat,lon,lat-1/m[1,1])[2]
    return v,level,ok,~bad&ok,dx,dy
def cloud(k,p,m):
    v,level,inside,valid,dx,dy=coverage(k,p,m)
    ny,nx=v.shape
    jy,jx=round(.5*ny),round(.5*nx)
    rng=np.random.default_rng(1220+k)
    candidates=np.column_stack(np.where(inside))
    sample=candidates[rng.choice(len(candidates),20000,replace=False)]
    y=p.calc_y.round().astype(int).to_numpy()
    x=p.calc_x.round().astype(int).to_numpy()
    out=[]
    for r1,r2 in [(1500,3000),(2000,5000)]:
        # Use a ring so no symbol from the test object is measured.
        km=int(np.ceil(r2/min(dx,dy)))
        a=np.arange(-km,km+1)
        rad=np.hypot(a[None,:]*dx,a[:,None]*dy)
        w=((rad>=r1)&(rad<r2)).astype(float)
        def avg(g):return fftconvolve(g.astype(float),w,mode='same')
        tot=avg(valid)
        for th in [100,150,190]:
            f=avg((level>=th)&valid)/np.maximum(tot,1.)
            ctrl=f[tuple(sample.T)]
            sorted_ctrl=np.sort(ctrl)
            for j,c in enumerate(p.itertuples()):
                obs=f[y[j],x[j]]
                rank=np.searchsorted(sorted_ctrl,obs)/len(ctrl)
                out.append(dict(scene=k,point=c.point,grade=c.grade,inner=r1,outer=r2,threshold=th,
                         area_support=tot[y[j],x[j]]/w.sum(),bright=obs,ctrl_mean=np.mean(ctrl),pct_below=rank))
    return out
def overall(k,p,m):
    # Project the four separate browse panels onto the small combined overview
    # by approximate corner-to-corner scaling, then count far away colour marks.
    # Original key on the right reads PHR_4 37, PHR_1 12.
    rect=[(85,613,226,792),(697,615,840,782),(91,77,225,240),(697,73,836,236)][k-1]
    x,y,x2,y2=rect
    cut=img(0)[y-6:y2+6,x-6:x2+6]
    height,width=img(k).shape[:2]
    px=p.calc_x*(x2-x)/width+6
    py=p.calc_y*(y2-y)/height+6
    r,g,b=np.moveaxis(cut.astype(int),2,0)
    choose=[(r>145)&(g>130)&(b<100),(r>150)&(b<90)&(g<90),
           (r<80)&(g>130)&(b>130),(g>120)&(r<90)&(b<90)][k-1]
    if k==2:choose|=(r>130)&(g>60)&(g<180)&(b<65)
    cy,cx=np.where(choose)
    pred=np.c_[px,py]
    dist=cKDTree(pred).query(np.c_[cx,cy])[0]
    inv=cKDTree(np.c_[cx,cy]).query(pred)[0]
    return dict(scene=k,rows=len(p),legend=[12,12,11,37][k-1],marked_pixels=len(cx),
                  marker_to_row_max=dist.max(),pixels_beyond10=(dist>10).sum(),row_to_marker_max=inv.max(),rows_beyond6=(inv>6).sum(),unmatched_point_numbers=" ".join(map(str,p.point.to_numpy()[inv>6])))
def main():
    tab=objects();fits=[];clouds=[];ovs=[]
    for k in range(1,5):
        p,m=fit(k,tab)
        fits.append(p)
        clouds+=cloud(k,p,m)
        ovs.append(overall(k,p,m))
    f=pd.concat(fits);f['area_per_pixel']=f.stated_m2/f.pixels
    f['nominal_ratio']=f.area_per_pixel/f.groupby('scene').area_per_pixel.transform('median')
    p=pd.DataFrame(ovs)
    print(p.round(2).to_string(index=False))
    print('mismatches',f[(abs(f.nominal_ratio-1)>.08)][['scene','point','pixels','stated_m2','area_per_pixel','nominal_ratio']].round(3).to_string(index=False))
    c=pd.DataFrame(clouds)
    q=c[(c.threshold==150)&(c.inner==1500)]
    print(q.groupby(['scene',q.grade>=4]).agg({'area_support':'min','pct_below':'mean','bright':'mean','ctrl_mean':'mean'}).round(3))
    for name,v in [('overview',p),('points',f),('bright',c)]:v.to_csv(R/f'phr_{name}.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()
