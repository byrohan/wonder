"""Test Wonder R381 with ETOPO texture, then propagate the registration uncertainty.

No Waitt brightness is used for fitting. The two transforms are fixed
before comparing the residual non-Waitt areas. No third calibration is fitted.
"""
from pathlib import Path
import hashlib,subprocess,csv,argparse
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter as blur,distance_transform_edt,map_coordinates
from pyproj import Geod
from netCDF4 import Dataset
from sea import H,ROT
from ranking import Chart
from terrain import layers,transfer,ROOT,fetch
from focus_report import load,pooled
from focus import LO,FROZEN
from reports import sweep
from repeat import src
from skyreport import coordinates
from ship_windows import LOC

BASE='https://www.ngdc.noaa.gov/thredds/fileServer/global/ETOPO2022/15s/15s_surface_elev_netcdf/'
FILE='ETOPO_2022_v1_15s_N15W180_surface.nc'
DIGEST='4680dc05ab7418f5deb27cfba6e6ca668ac7903e82fb929777b674872c7a143b'
A=np.array([[-2.00615,4.72586],[-4.74026,-2.00855]])
CENTRE=np.array([559.102,458.382])
REF=np.array([-176.617361,.807176])
EARTH=Geod(ellps='WGS84')
BOXES={**LOC,'NW88':((88,-12),(10,10)),'K':((52,-14),(10,10))}

def get_depth():
    p=ROOT/FILE
    if not p.exists():
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','-fsSL','--retry','2',
            '--max-filesize','53000000','--max-time','240',BASE+FILE,'-o',str(p)],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==DIGEST
    with Dataset(p) as d:
        np.testing.assert_allclose(d['lat'][:800],(np.arange(800)+.5)/240.)
        np.testing.assert_allclose(d['lon'][:1400],-180+(np.arange(1400)+.5)/240.)
        return np.array(d['z'][:800,:1400],float)

def affine(lon,lat):
    az,_,d=EARTH.inv(np.full(lon.shape,REF[0]),np.full(lon.shape,REF[1]),lon,lat)
    en=np.stack([np.sin(np.deg2rad(az)),np.cos(np.deg2rad(az))],-1)*(d[...,None]/1852.)
    return CENTRE+en@ROT.T@A.T

def positions(chart,x,y):
    # Invert the two chart registrations for the *same* pixel centres.
    z=(x+1j*y-chart.origin)/chart.mult
    old=np.column_stack([H[0]-360.+z.real/60,H[1]-z.imag/60])
    en=(np.column_stack([x,y])-CENTRE)@np.linalg.inv(A).T@ROT
    east,north=en.T
    lon,lat,_=EARTH.fwd(np.full(len(x),REF[0]),np.full(len(y),REF[1]),
                   np.rad2deg(np.arctan2(east,north)),np.hypot(east,north)*1852.)
    np.testing.assert_allclose(affine(lon,lat),np.stack([x,y],-1),atol=1.e-7,rtol=0)
    return old,np.column_stack([lon,lat])

def corr(a,b):
    u=a-a.mean();v=b-b.mean()
    return (u*v).sum()/np.sqrt(np.square(u).sum()*np.square(v).sum())

def test(chart,covered,out):
    z=get_depth()
    rgb=np.asarray(Image.open(src('chart.jpg')).convert('RGB'),float)
    gray=rgb.mean(2)
    dist=distance_transform_edt(chart.gray)
    xtra=np.indices(gray.shape)[0]
    texture=[np.sqrt(np.maximum(0,blur(gray*gray,s)-blur(gray,s)**2)) for s in [1.,1.7,2.5]]
    ratios=[]
    for region,test in [('north',xtra<276),('middle',(xtra>=276)&(xtra<385)),('south',(xtra>=400)&(xtra<560))]:
        y,x=np.where(test&(dist>4.))
        a,b=positions(chart,x,y)
        def flag(p):
            i,j=np.floor(((p+[360.,0.]-H)*60+[180,260])/2).astype(int).T
            return covered[j,i]
        keep=((flag(a)<.001)&(flag(b)<.001)) if region!='south' else ((flag(a)>.8)&(flag(b)>.8))
        x,y=x[keep],y[keep]
        u,v=[((p[keep]+[180.,0.])*240.-.5)[:,::-1].T for p in (a,b)]
        assert min(u.min(),v.min())>33 and max(u[0].max(),v[0].max())<766
        for order,feature in enumerate(['slope','relief']):
            ref=np.log1p(np.hypot(*np.gradient(blur(z,1.)))) if not order else np.log1p(blur((blur(z,1.)-blur(z,7.))**2,2.))
            old,new=[map_coordinates(ref,p,order=1) for p in [u,v]]
            for w,texture_map in zip([1.,1.7,2.5],texture):
                score=texture_map[y,x]
                original=corr(score,old);fitted=corr(score,new)
                checks=[]
                for side in [32,48,64]:
                    ids=(x//side)*100+(y//side)
                    for block in np.unique(ids):
                        m=(ids!=block)
                        checks.append(corr(score[m],new[m])-corr(score[m],old[m]))
                opt=[]
                if w==1.7:
                    # An offset is added to the ETOPO sampling locations.
                    for p in [u,v]:
                        choices=[]
                        for i in range(-32,33,2):
                            for j in range(-32,33,2):
                                t=map_coordinates(ref,p+np.array([[i],[j]]),order=1)
                                choices.append((corr(score,t),i/4.,j/4.))
                        opt.extend(max(choices))
                    print(region,len(x),feature,'r before after, omit range, best shift tests',
                          np.round([original,fitted,min(checks),max(checks),*opt],4),flush=True)
                ratios.append([region,len(x),feature,w,original,fitted,min(checks),max(checks),
                    *opt,*(['']*(6-len(opt)))])
    if out:
        with open(out+'-fit.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow('region pixels terrain sigma islands texture lowGain highGain bestOld northOld eastOld bestNew northNew eastNew'.split())
            w.writerows(ratios)

def pixelmask(gray,xy):
    x,y=np.rint(xy).astype(int).T
    ok=(x>=0)&(x<gray.shape[1])&(y>=0)&(y<gray.shape[0])
    u=np.zeros(len(x),bool);u[ok]=gray[y[ok],x[ok]]
    return u

def evaluate(prior,base,extra,T,m,credit):
    det=np.clip(base+credit*extra,0.,1.)
    raw=prior*(1.-det)
    post=raw/raw.sum()
    rate=(T@det.ravel()).reshape(m.shape[1:])
    found=(m*rate).sum((1,2))
    models=np.concatenate([m*(1.-rate)/(1.-found[:,None,None]),(T@post.ravel()).reshape(1,*m.shape[1:])/4])
    return models

def overlap(studies,out):
    from gaps26 import raster
    from review_areas import LOC as sites
    points=LO+np.indices(next(iter(studies.values())).shape).transpose(1,2,0)+.5
    mask,x,y,spacing=raster(3600)
    rows=[]
    for site in ['joint','NW83','core','mid','shared','constant','adaptive','G2','B26']:
        centre,span=sites[site]
        a,b=np.array(centre)@ROT
        radius=np.linalg.norm(span)
        i=np.flatnonzero(abs(y-b)<radius);j=np.flatnonzero(abs(x-a)<radius)
        raw=mask[np.ix_(i,j)]
        xy=np.stack(np.meshgrid(x[j],y[i]),-1)@ROT.T
        take=(abs(xy-centre)<span).all(2)
        assert abs(take.sum()*spacing**2-4*span[0]*span[1])<.15
        covered=(raw[take]>0).mean()
        cells=(abs(points-centre)<span).all(2)
        assert cells.sum()==4*span[0]*span[1]
        for k in ['regional','Olive','carry']:
            def family(name):return 'Olive' if name=='Olive' else 'carry' if name.endswith('carry') else 'regional'
            arr=np.array([m[cells].sum() for (_,_,name),m in studies.items() if family(name)==k])
            rows.append([site,*centre,*span,*coordinates(np.array(centre)),k,len(arr),int(cells.sum()),covered,
                         arr.min(),np.median(arr),arr.max()])
    if out:
        with open(out+'-overlap.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow('site s b halfLength halfWidth lat lon family cases sqNM depthColor low median high'.split())
            w.writerows(rows)


def robust(studies,out):
    # Same possible centres for all three orientations at 1 NM spacing.
    sizes=[(20,20),(40,10),(10,40)]
    def values(arr):
        t=np.pad(arr,((1,0),(1,0))).cumsum(0).cumsum(1)
        def area(x,y):
            q=t[x:,y:]+t[:-x,:-y]-t[x:,:-y]-t[:-x,y:]
            i,j=20-x//2,20-y//2
            return q[i:i+arr.shape[0]-39,j:j+arr.shape[1]-39]
        return np.stack([area(*p) for p in sizes])
    fixed={'jointEast':(13,24,1),'adaptive':(6,20,1),'constant':(18,28,1),'mid':(20,28,0),'G2':(88,-16,0),
           'B26':(-48,-26,0),'NE15':(15,22,0),'NW83':(83,-13,0)}
    rows=[];detail=[]
    for group in ['pairing','regional','persistent','Olive']:
        ids=[];best=[];least=None
        for (scale,credit,name),a in studies.items():
            if group=='regional' and (name.endswith('carry') or name=='Olive'):continue
            if group=='pairing' and name.endswith('carry'):continue
            if group=='Olive' and name!='Olive':continue
            z=values(a)
            ids.append((scale,credit,name))
            best.append(z.max())
            least=z/z.max() if least is None else np.minimum(least,z/z.max())
        picked=fixed.copy()
        for i in range(3):
            j,k=np.unravel_index(least[i].argmax(),least[i].shape)
            picked['joint'+str(i)]=(*(LO+20+[j,k]),i)
        scores=[]
        for key in ids:
            a=studies[key]
            v=[]
            for label,(s,b,i) in picked.items():
                u,w=np.array(sizes[i])//2
                j,k=np.array([s,b])-LO
                v.append(a[j-u:j+u,k-w:k+w].sum())
            scores.append(v)
            if group=='persistent':
                detail.append([*key,values(a).max(),*v[:len(fixed)]])
        for i,(tag,(s,b,kind)) in enumerate(picked.items()):
            j,k=np.array([s,b])-LO-20
            val=np.array(scores)[:,i];r=val/np.array(best)
            np.testing.assert_allclose(least[kind,j,k],r.min(),atol=1.e-9)
            if tag.startswith('joint'):
                print('common',group,tag,s,b,'relative and mass %',
                      np.round(100*np.r_[r.min(),val.min(),val.max()],3))
            rows.append([group,len(ids),tag,s,b,*sizes[kind],*coordinates(np.array([s,b])),
                         r.min(),val.min(),val.max(),*ids[int(r.argmin())]])
    if out:
        with open(out+'-joint.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow('family cases candidate s b length width lat lon relative low high bindingBlend credit model'.split())
            w.writerows(rows)
        with open(out+'-fixed.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['blend','credit','model','best',*fixed]);w.writerows(detail)


def compare(chart,covered,out):
    prior,l=layers();outside=l['rest0'];T=transfer(1)
    data=load()
    ix=[j for j,k in enumerate(data[1]) if k.endswith('_open_noSurvey')]
    names=[data[1][j].split('_open')[0] for j in ix]
    m=pooled(data)[3][ix];assert len(names)==12
    xy=np.indices(m.shape[1:]).transpose(1,2,0)+LO+.5
    sites={name:(abs(xy-q)<size).all(-1) for name,(q,size) in BOXES.items()}
    # Match the original 25 samples per prior cell. Restrict to chart support.
    ys,xs=np.mgrid[-259:300:2,-179:180:2]
    keep=(abs(xs)<139)&(abs(ys)<124)
    assert not np.any(chart.cover[~keep])
    base=np.column_stack([xs[keep],ys[keep]])
    rows=[];gaps=[];studies={}
    for res in [5,10]:
        offsets=(np.arange(res)+.5)*2/res-1.
        pts=np.concatenate([base+[a,b] for a in offsets for b in offsets])
        ll=H-[360.,0.]+pts/60.
        old=chart.origin+(pts[:,0]-1j*pts[:,1])*chart.mult
        old=np.column_stack([old.real,old.imag])
        new=affine(*ll.T)
        for ratio in [0.,.25,.5,.75,1.]:
            g=np.zeros_like(prior)
            g[keep]=pixelmask(chart.gray,old+ratio*(new-old)).reshape(res*res,-1).mean(0)
            if ratio==0 and res==5:np.testing.assert_allclose(g,chart.cover,atol=1.e-8)
            extra=np.maximum(g-covered,0.)
            det=np.clip(outside+.9*extra,0.,1.)
            raw=prior*(1.-det)
            post=raw/raw.sum()
            half=(1+np.searchsorted(np.sort(post.ravel())[::-1].cumsum(),.5))*4
            rate=(T@det.ravel()).reshape(m.shape[1:])
            outside_chart=(T@extra.ravel()).reshape(m.shape[1:])
            cover=(T@g.ravel()).reshape(m.shape[1:])
            found=(m*rate).sum((1,2))
            models=np.concatenate([m*(1.-rate)/(1.-found[:,None,None]),(T@post.ravel()).reshape(1,*m.shape[1:])/4])
            if res==10:
                for credit in [.5,.9,1.]:
                    newmodels=evaluate(prior,outside,extra,T,m,credit)
                    if credit==.9:np.testing.assert_allclose(newmodels,models)
                    for name,image in zip(names+['Olive'],newmodels):
                        studies[(ratio,credit,name)]=image
            for k,area in sites.items():
                gaps.append([res,ratio,k,cover[area].mean(),outside_chart[area].mean(),rate[area].mean()])
            for name,score,d in zip(names+['Olive'],models,[*found,1.-raw.sum()]):
                q,mass,_=sweep(score,10)
                vals=[score[area].sum() for area in sites.values()]
                rows.append([res,ratio,name,*q,*coordinates(q),mass,d,*vals])
            print('cover',res,ratio,'total extra detection half',round(g.sum()*4,2),round(extra.sum()*4,2),
                  round(1.-raw.sum(),5),half,'Olive',q,round(mass,5),flush=True)
    robust(studies,out)
    overlap(studies,out)
    if out:
        for suff,head,rows0 in [('-areas','n blend site gray extra detect'.split(),gaps),
              ('',['n','blend','model','s','b','lat','lon','peak','detected',*sites],rows)]:
            with open(out+suff+'.csv','w',newline='') as f:
                w=csv.writer(f);w.writerow(head);w.writerows(rows0)
    return studies

def run(out):
    fetch();chart=Chart()
    assert chart.gray.sum()==93728
    with np.load(ROOT/'waitt_lines.npz') as f:covered=f['data'].astype(float)
    test(chart,covered,out);compare(chart,covered,out)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    run(p.parse_args().out)
