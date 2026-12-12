"""Check browse orientation using overlap between successive granules. No data resale or republication."""
from .worldview import *
from scipy.ndimage import gaussian_filter
from scipy.signal import correlate
from scipy.spatial import cKDTree
from shapely.geometry import shape
def read(r):
    with Image.open(NET/('look-'+r['id']+'.jpg')) as f:return np.array(f.convert('L')).astype(float)
def common(a,b):
    # Estimate duplicated rows in the raw JPEG browse by normalized correlation.
    # Normalize a single stack of cross-strip stripes at the same column.
    a=gaussian_filter(a,1.25);b=gaussian_filter(b,1.25)
    a=a[-254:,50:-50:3];b=b[:254,50:-50:3]
    p=a.shape[1]
    values=[]
    for d in range(50,231):
        x=a[-d:];y=b[:d]
        k=x-x.mean();l=y-y.mean()
        values.append((np.sum(k*l)/np.sqrt(np.sum(k*k)*np.sum(l*l)),d))
    return max(values)
def orientation():
    reports=[];rows=list(records())
    for k in [0,10]:
        for j in range(k,k+9):
            r,g=rows[j];u,h=rows[j+1]
            a,b=read(r),read(u)
            forward,count=common(a,b);reverse,other=common(b,a)
            physical=metrics(g).intersection(metrics(h)).area/metrics(g).area
            reports.append(dict(pass_no=k//10+1,idx=j,first=r['id'],second=u['id'],forward=forward,d= count,reverse=reverse,r=other,expected_rows=physical*len(a)))
    df=pd.DataFrame(reports)
    print(df[['idx','forward','d','reverse','r','expected_rows']].round(3).to_string(index=False))
    df.to_csv(R/'wv_browse_orientation.csv',index=False,float_format='%.6f')
if __name__=='__main__':orientation()

def raster_xy(g,dims,mirror=False):
    h,w=dims
    # Fit maps from corners SE, NE, NW, SW. Use bilinear positions in a
    # tangent frame. Repeat with swapped left and right as an orientation test.
    points=np.array(metrics(g).exterior.coords)[:4]
    se,ne_,nw,sw=points
    assert nw[0]<ne_[0] and sw[0]<se[0] and se[1]<ne_[1] and sw[1]<nw[1]
    s=(np.arange(w)+.5)[None,:]/w;t=(np.arange(h)+.5)[:,None]/h
    if mirror:s=1-s
    return tuple(((1-t)*((1-s)*nw[i]+s*ne_[i])+t*((1-s)*sw[i]+s*se[i])) for i in (0,1))
def signal():
    z=json.loads((R/'wv_windows.geojson').read_bytes())
    out=[]
    for feat in z['features']:
        which=feat['properties']['case'];target=metrics(shape(feat['geometry']))
        sh.prepare(target)
        for j,(r,g) in enumerate(records()):
            if r['id']not in feat['properties']['granules'].split():continue
            a=read(r)
            for flip in [False,True]:
                e,n=raster_xy(g,a.shape,mirror=flip)
                low=gaussian_filter(a,2)
                offset=[(0.,0.),(-500.,0.),(500.,0.),(0.,-500.),(0.,500.)]
                paired=np.stack([sh.contains_xy(target,e+u,n+v)for u,v in offset])
                for m,(dx,dy) in zip(paired,offset):
                    if m.sum()<50:continue
                    out.append(dict(which=which,code=r['id'],flip=int(flip),dx=dx,dy=dy,n=m.sum(),
                             native=round(np.median(a[m]),3),overall=round(np.median(a),3),
                             q10=np.percentile(low[m],10),q90=np.percentile(low[m],90),
                             p_ge150=np.mean(low[m]>=150),p_ge190=np.mean(low[m]>=190),
                             p_ge_global_90=np.mean(low[m]>np.percentile(low,90)),
                             all_ge150=np.mean(low>=150),all_ge190=np.mean(low>=190)))
    df=pd.DataFrame(out)
    df.to_csv(R/'wv_preview.csv',index=False,float_format='%.6f')
    print(df[(df.dx==0)&(df.dy==0)][['which','code','flip','n','native','overall','p_ge150','p_ge190','p_ge_global_90']].round(3).to_string(index=False))
if __name__=='__main__':signal()
