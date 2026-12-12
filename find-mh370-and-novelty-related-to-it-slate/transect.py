"""Register the 29 March chart independently of the photo log. Compare feasible translations."""
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from register import *
from footprints import records

THETA=np.radians(-18.65)
A=np.array([[np.cos(THETA),-np.sin(THETA)],[np.sin(THETA),np.cos(THETA)]])
MID=[240.,199.]
P_NAMES=['origin_x','origin_y','km_px','angle']
CAMERA=lambda: pd.read_csv(R/'alignment.csv').set_index('fit')[P_NAMES]
u=np.arange(-35,136.01,.1)
v=np.arange(-77,-33,.1)
U,V=np.meshgrid(u,v,indexing='ij')


def screen():
    # Second long band from the top of the 29 March chart. This window
    # omits the adjacent bands and contains no overprinted model tracks.
    xy=np.stack([U,V],axis=-1)@A.T+MID
    color=[]
    for m in [15,16]:
        a=image(m,1)
        z=np.minimum(a[:,:,0],a[:,:,1])-a[:,:,2]
        color.append(ndi.map_coordinates(z,[xy[...,1],xy[...,0]],order=1))
    return np.mean(color,axis=0)


def fitband(colors,threshold):
    a=colors>threshold
    top=v[np.argmax(a,axis=1)]
    bottom=v[len(v)-1-np.argmax(a[:,::-1],axis=1)]
    good=(u>=-15)&(u<=115)
    assert a[good].sum(1).min()>250
    f=np.poly1d(np.polyfit(u[good],bottom[good],2))
    g=np.poly1d(np.polyfit(u[good],top[good],2))
    l=u[np.argmax(a,axis=0)]
    r=u[len(u)-1-np.argmax(a[::-1,:],axis=0)]
    # The scallops at both ends are additional evidence of three strokes.
    from scipy.signal import find_peaks
    inds=find_peaks(ndi.gaussian_filter1d(r-l,6),distance=55,prominence=.25)[0]
    inds=inds[(v[inds]>=-71)&(v[inds]<=-40)]
    assert len(inds)==3
    return f,g,a,np.mean((bottom-top)[good]),inds,l,r


def sample_uv(xy,p):
    return (project(local(xy),p)-MID)@A


def calculate():
    cams=CAMERA()
    z=screen()
    table=pd.read_csv(R/'translations.csv')
    phot=records().query('21 < day < 22')
    pos=phot[['lon','lat']].to_numpy()
    coords=table[['t1_lon','t1_lat','t2_lon','t2_lat']].to_numpy().reshape(-1,2)
    rows=[]
    labels=[]
    hits=[]
    for threshold in (45,80,115):
        bottom,top,a,width,inds,l,r=fitband(z,threshold)
        for lab,cam in cams.iterrows():
            p=cam.to_numpy()
            pix=p[2]
            q=sample_uv(pos,p)
            labels.append(dict(fit=lab,threshold=threshold,width_km=width*pix,
              spacing_nm=width*pix/3/1.852,cap_spacing_nm=np.mean(np.diff(v[inds]))*pix/1.852,peaks_px=' '.join(f'{x:.1f}' for x in v[inds]),
              cap_left=' '.join(f'{x:.1f}' for x in l[inds]),cap_right=' '.join(f'{x:.1f}' for x in r[inds])))
            for method in ['rendered','table14']:
                step=width/3 if method=='rendered' else 15*1.852/pix
                def offset(uv):
                    x,y=uv.T
                    return y-(bottom(x)-step/2)
                # Positive is toward the southern side in chart coordinates.
                off=offset(q)
                ij=np.rint((q-[u[0],v[0]])*10).astype(int)
                for photo,uv,dt,ok in zip(phot.photo,q,off,a[ij[:,0],ij[:,1]]):
                    rows.append(dict(fit=lab,threshold=threshold,method=method,photo=photo,u=uv[0],v=uv[1],
                        axis_offset_km=dt*pix,inside=bool(ok),in_southern_third=bool(ok and abs(dt)<step/2)))
                c=sample_uv(coords,p)
                x,y=np.rint((c-[u[0],v[0]])*10).astype(int).T
                within=(x>=0)&(y>=0)&(x<len(u))&(y<len(v))
                within[within]=a[x[within],y[within]]
                third=within&(abs(offset(c))<step/2)
                for tag,mask in [('full_band',within),('southern_third',third)]:
                    keep=mask.reshape(-1,2).all(1)
                    for dep in (0,15):
                        sub=table[keep&(table.depth==dep)]
                        assert len(sub[sub.translation_km==0])==1
                        current=sub.loc[sub.translation_km==0,'best_km'].iloc[0]
                        wins=sub[sub.best_km<current]
                        hits.append(dict(fit=lab,threshold=threshold,method=method,rule=tag,depth=dep,
                            controls=len(sub)-1,improve=len(wins),min_shift=sub.translation_km.min(),
                            max_shift=sub.translation_km.max(),best_shift=sub.loc[sub.best_km.idxmin(),'translation_km'],
                            best_km=sub.best_km.min(),actual_km=current))
    for name,data in [('band',labels),('anchors',rows),('restricted',hits)]:
        s=pd.DataFrame(data)
        s.to_csv(R/(name+'.csv'),index=False,float_format='%.6f')
        x=s[(s.fit=='pooled')&(s.threshold==80)]
        if name=='anchors':x=x[x.method=='rendered']
        print(x.round(3).to_string(index=False))
        if name=='anchors':print('all in third',s.in_southern_third.sum(),len(s),'max abs offset',abs(s.axis_offset_km).max())
        if name=='restricted':print(s.groupby(['rule','depth'])[['controls','improve','best_shift']].agg(['min','max']))


if __name__=='__main__':calculate()
