"""Can the four features be treated as independent, co-emitted tracers? Sensitivities only."""
from .phr import objects
from .buoy_check import *
from itertools import combinations,product
from grid import local
from pyproj.enums import TransformDirection
def span(x,y):
    a,b=np.array(list(combinations(range(4),2))).T
    return np.max(GEOD.inv(x[...,a],y[...,a],x[...,b],y[...,b])[2],axis=-1)
def tests():
    t=objects();q=t[(t.scene==4)&t.point.between(2,5)]
    x,y=q.lon.values,q.lat.values
    origin=np.array([x.mean(),y.mean()])
    rot=local(*origin)
    a,b=rot.transform(x,y)
    theta=np.deg2rad(np.arange(0,180,2))[:,None]
    xx,yy=rot.transform(a*np.cos(theta)-b*np.sin(theta),a*np.sin(theta)+b*np.cos(theta),direction=TransformDirection.INVERSE)
    dx,dy=xx.ravel(),yy.ravel()
    d=span(x,y)
    assert 251<d<252
    shifts=[]
    for model in ['glob','g12']:
        for t0 in [.5,0.]:
            for depth,w,turn in product([0,15],[0.,.01,.015,.02,.025,.03],[-20.,-10.,0.,10.,20.]):
                if w==0 and turn!=0:continue
                def calc(x,y,z=w,phi=turn,step=1):
                    return integrate(x,y,FRANCE,CRASH,(depth,z,phi),model,step=step,cen=t0)
                u,v=calc(dx,dy)
                u=u.reshape(xx.shape);v=v.reshape(xx.shape)
                diam=span(u,v)
                x0,y0=u[0],v[0]
                dist=np.array([distance(x0,y0,m)for m in ('ga','ref')])
                back=integrate(x0,y0,CRASH,FRANCE,(depth,w,turn),model,step=1,cen=t0)
                rt=np.max(GEOD.inv(x,y,*back)[2])
                shift=np.max(GEOD.inv(x0,y0,*calc(x,y,step=.5))[2])
                r=dict(model=model,time_offset=t0,depth=depth,pct=w*100,turn=turn,lon=x0.mean(),lat=y0.mean(),max_nm=np.max(abs(dist))/1.852,
                  diam_m=diam[0],rot_min=diam.min(),rot_max=diam.max(),rot_lower=np.sum(diam<=diam[0]),rot_n=len(diam),roundtrip_m=rt,halfstep_m=shift)
                # Perturb a single object's wind response. Include both signs, all choices.
                for name,dw,da in [('pp001',.00001,0.),('pp010',.0001,0.),('pp100',.001,0.),('deg01',0.,.1),('deg10',0.,1.)]:
                    for sign in [1,-1]:
                        if w+sign*dw<0:continue
                        ax,ay=calc(x,y,w+sign*dw,turn+sign*da)
                        dd=GEOD.inv(x0,y0,ax,ay)[2]
                        if sign==1:new=[]
                        for k in range(4):
                            nx,ny=x0.copy(),y0.copy();nx[k]=ax[k];ny[k]=ay[k]
                            new.append(span(nx,ny))
                    r[name+'_median']=np.median(new);r[name+'_min']=min(new);r[name+'_max']=max(new)
                shifts.append(r)
    a=pd.DataFrame(shifts)
    assert np.isfinite(a.diam_m).all()
    a.to_csv(R/'phr_rewind.csv',index=False,float_format='%.7f')
    assert len(a)==208
    print('numerical errors m',a[['roundtrip_m','halfstep_m']].max().round(2))
    pairs=a.pivot(index=['time_offset','depth','pct','turn'],columns='model')
    out=[]
    for lim in [1000,25,15,10]:
        p=pairs[pairs.max_nm.max(axis=1)<=lim]
        sep=GEOD.inv(p.lon.glob,p.lat.glob,p.lon.g12,p.lat.g12)[2]/1000
        print('lim',lim,'n',len(p),'sep km',np.round(np.percentile(sep,[0,50,100]),2))
        for key in ['diam_m','pp001_median','pp010_median','pp100_median','deg01_median','deg10_median']:
            w=p[key].max(axis=1)
            out.append(dict(both_arc_nm=lim,metric=key,n=len(w),under200=(w<=200).sum(),under251=(w<=251.285).sum(),under600=(w<=600).sum(),minimum=w.min(),median=w.median(),maximum=w.max(),intermodel_km=np.median(sep)))
    b=pd.DataFrame(out)
    b.to_csv(R/'phr_rewind_summary.csv',index=False,float_format='%.6f')
    print(b.round(2).to_string(index=False))
def buoys():
    t=pairs(2014,0,15.25)
    t=t[t.state=='on'].copy()
    lon=t.longitude.values;lat=t.latitude.values
    x=t.x1.values;y=t.y1.values
    ref=GEOD.inv(x,y,np.full(len(t),91.355),np.full(len(t),-34.452))[2]/1000
    df=pd.DataFrame(dict(id=t.ID,site_km=ref,stationary_km=GEOD.inv(x,y,lon,lat)[2]/1000))
    for model in ['glob','g12']:
        u,v=integrate(x,y,15.25,0,'15m',model,step=1)
        df[model+'_km']=GEOD.inv(u,v,lon,lat)[2]/1000
    print('buoy min, median and max km')
    print(df.iloc[:,1:].agg(['min','median','max']).round(1))
    df.to_csv(R/'phr_buoys.csv',index=False,float_format='%.5f')
if __name__=='__main__':
    buoys();tests()
