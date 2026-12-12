"""Register the odd-numbered Z2 chart series on two independent panels using border ticks."""
from .gp_layout import *
from .gp_trials import table,AZ
from .phoenix_forms import source
import pymupdf
from scipy.optimize import least_squares
from quality_control import segments
# Blue border ticks, spaced by 2 minutes. Columns are longitude and rows latitude.
# One axis graticule per chart is labelled. The same underlying chart is reused
# on several pages for 17–21. Count once. No contact coordinates or red lines used here.
TICKS={
 35:(93+10/60,-34-40/60,
     [24,96,169,241,313,385,457,529],[24,96,168,241,313,385,457,529],
     [60,147,234,322,409],[61,148,235,323,410],4,1,42.3),
 48:(93+50/60,-34-10/60,
     [59,204,350,496,640,786,931,1076],[52,197,343,489,633,778,924,1069],
     [154,329,504,679,854],[164,339,514,689,864],3,3,21.1)}
# Red dot centre checks on the two panels.
GCP={35:{17:(449,159),18:(475,118),19:(433,195),20:(267,360),21:(273,352.5)},48:{22:(603,449)}}
def image(page):
    with pymupdf.open(source())as d:
        a=max(d[page-1].get_images(),key=lambda z:z[2]*z[3])
        im=pymupdf.Pixmap(d,a[0])
        return np.frombuffer(im.samples,dtype='uint8').reshape(im.height,im.width,3).astype(int)
def rectify(page):
    img=image(page);h,w=img.shape[:2]
    lon,lat,top,bottom,left,right,ix,iy,px=TICKS[page]
    x=np.r_[top,bottom];y=np.repeat([0,h-1],len(top))
    lonvals=lon+np.tile(np.arange(len(top))-ix,2)/30
    i=np.repeat([0,w-1],len(left));j=np.r_[left,right]
    latvals=lat-np.tile(np.arange(len(left))-iy,2)/30
    def loss(t):
        a,b,s,d=t
        return np.r_[ (BACK.transform(a+x*s,b-y*d)[0]-lonvals)*92000,
                      (BACK.transform(a+i*s,b-j*d)[1]-latvals)*111000 ]
    m,n=P.transform(lon,lat)
    sol=least_squares(loss,[m-top[ix]*px,n+left[iy]*px,px,px])
    a,b,s,d=sol.x
    err=np.sqrt(np.mean(loss(sol.x)**2))
    def proj(x,y):return np.stack((a+x*s,b-y*d),axis=-1)
    return img,proj,err,s,d
def extract(page):
    im,tr,err,s,d=rectify(page)
    print('Page',page,'tick RMS',round(err,1),'scale',round(s,3),round(d,3))
    h,w=im.shape[:2]
    r,g,b=np.moveaxis(im,2,0)
    y,x=np.where((r>np.maximum(g,b)+35)&(g<140))
    coords=tr(x,y)
    values=(coords-ZERO)@NW
    out=[];dots=[]
    tb=table().set_index('key')
    for n,(x0,y0) in GCP[page].items():
        z=tb.loc[f'GP{n:03d}']
        dist=float(np.linalg.norm(tr(x0,y0)-P.transform(z.lon,z.lat)))
        dots.append(dict(page=page,contact=z.name,x=x0,y=y0,dist_m=dist))
    # Manually read labels at these approximate x+y. Use only red pixels along
    # that diagonal, far from labels on the other lines, before projecting.
    ref,step=(705,53.5) if page==35 else (1406,107)
    for line in range(5,30,2):
        expected=ref+(13-line)*step*.5
        use=np.abs(x+y-expected)<.24*step
        if use.sum()<45:continue
        # 8 equally spaced pieces across the chart. Report typical scatter.
        v=values[use];u=coords[use]
        rel=(u-ZERO)@DIR
        mids=np.array([np.median(w)for w in np.array_split(v[rel.argsort()],8)])
        out.append(dict(page=page,line=line,red_n=use.sum(),scale_x=s,scale_y=d,tick_rms=err,
                        nadir_ref_m=np.median(v),chain_m=np.median(rel),nominal_m=posline(line).item(),
                        delta_m=np.median(v)-posline(line),med_min=mids.min(),med_max=mids.max()))
    return pd.DataFrame(out),pd.DataFrame(dots)
def compare():
    data=[extract(pg)for pg in TICKS]
    a,b=[pd.concat(g,ignore_index=True)for g in zip(*data)]
    a.to_csv(R/'gp_odd.csv',index=False,float_format='%.5f')
    b.to_csv(R/'gp_dots.csv',index=False,float_format='%.5f')
    print(a[['page','line','red_n','nadir_ref_m','nominal_m','delta_m']].round(1).to_string(index=False))
    print(b.round(1).to_string(index=False))
    rows=[]
    for i,(x,y,l,p)in enumerate(segments):
        u,v=z2([x,l],[y,p])
        for k,j in enumerate([11,13,15]):
            a0=posline(j);d=v-a0
            rows.append(dict(segment=i+1,line=j,nw_start=d[0],nw_end=d[1],lo_m=np.min(abs(d)),hi_m=np.max(abs(d)),chain_start=u[0],chain_end=u[1],length_m=np.hypot(*(np.diff(c)[0] for c in (u,v)))))
    f=pd.DataFrame(rows)
    print(f.round(1).to_string(index=False))
    f.to_csv(R/'gp_lpd.csv',index=False,float_format='%.4f')
if __name__=='__main__':compare()
