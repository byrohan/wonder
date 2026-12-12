"""Independent native-component replication. Use labelled tiles joined via shared cells."""
import numpy as np
import csv
from scipy.ndimage import label
from scipy.sparse import coo_matrix,csgraph
from rasterio.windows import Window
from grid import open_all,take,GEOD,SITES,RESULTS

def pieces(ds,B):
    for i in range(0,ds.height,B):
        for j in range(0,ds.width,B):
            h=min(B,ds.height-i)
            w=min(B,ds.width-j)
            # Overlap with next pieces by one entire row and column for diagonal contacts.
            yield (i,j,h,w,Window(j,i,w+int(j+w<ds.width),h+int(i+h<ds.height)))

def block(ds,win):
    a=ds.read(1,window=win)
    if not a.any(): return np.ones(a.shape,np.int32),1
    return label(a==0,np.ones((3,3)))
def assemble(ds,B):
    top={}
    edges=[]
    counts=[0,0] # 0 positive imagery, 1 exterior
    offset={}
    def join(a,b):
        ok=a>0
        assert np.array_equal(ok,b>0)
        if ok.any():edges.extend(np.unique(np.stack([a[ok],b[ok]],axis=-1),axis=0).tolist())
    def border(a):
        for k in np.unique(a[a>0]): edges.append((1,k))
    for i,j,h,w,win in pieces(ds,B):
        if j==0 and i%(B*10)==0: print('tile row',i,'/',ds.height,flush=True)
        a,n=block(ds,win)
        u=len(counts)-1
        offset[i,j]=(u,n)
        if n:
            counts.extend(np.bincount(a[:h,:w].ravel(),minlength=n+1)[1:])
            a[a>0]+=u
        if i: join(a[0],top[j])
        else: border(a[0])
        if j: join(a[:,0],left)
        else: border(a[:,0])
        top[j]=a[-1].copy()
        left=a[:,-1].copy()
        if i+h==ds.height:border(top[j])
        if j+w==ds.width:border(left)
    m=len(counts)
    g=coo_matrix((np.ones(len(edges),np.uint8),np.array(edges).T),shape=(m,m))
    _,idx=csgraph.connected_components(g,directed=False)
    count=np.bincount(idx,weights=counts).astype(int)
    count[idx[1]]=0
    assert idx[0]==0 and idx[1]==1 and count[0]==0
    return offset,idx,count
def overlay(d,B,offset,idx,count):
    ds=d['tow']
    t=ds.transform
    totals={k:np.zeros(len(count),np.int64) for k in ['all','auv','gp','dhj','none','x','y']}
    totals['km2']=np.zeros(len(count))
    # WGS84 Jacobian midpoint rule per native row. Error of order (d_lat in rad)^2.
    e2=GEOD.es
    lat=np.radians(t.f+(np.arange(ds.height)+.5)*t.e)
    areas=-(GEOD.a/1000)**2*np.radians(t.a)*np.radians(t.e)*(1-e2)*np.cos(lat)/(1-e2*np.sin(lat)**2)**2
    for i,j,h,w,win in pieces(ds,B):
        u,n=offset[i,j]
        lut=np.r_[0,idx[u+1:u+1+n]]
        lut[count[lut]==0]=0
        if not lut.any(): continue
        a,n2=block(ds,win)
        assert n==n2
        ids=lut[a[:h,:w]]
        r,c=np.nonzero(ids)
        if not len(r): continue
        idv=ids[r,c]
        r+=i
        c+=j
        x=t.c+(c+.5)*t.a
        y=t.f+(r+.5)*t.e
        anyfill=np.zeros(len(r),bool)
        def add(k,w):
            a=np.bincount(idv,weights=w).astype(np.int64)
            totals[k][:len(a)]+=a
        ar=np.bincount(idv,weights=areas[r])
        totals['km2'][:len(ar)]+=ar
        add('all',None)
        add('x',c)
        add('y',r)
        for k in ['auv','gp','dhj']:
            pos=take(d[k],x,y)>0
            anyfill |= pos
            add(k,pos)
        add('none',~anyfill)
    assert np.array_equal(totals['all'],count)
    return totals
def near(d,lon,lat,k):
    s=d[k]
    u,v=s.index(lon,lat)
    t=s.transform
    best=(np.inf,None,None)
    # 0.4° each way minimum covers a 32 km radius here.
    h,w=int(-.41/t.e),int(.41/t.a)
    for i in range(max(u-h,0),min(u+h,s.height),512):
        j=max(v-w,0)
        if j>=s.width or v+w<0:continue
        a=s.read(1,window=Window(j,i,min(v+w,s.width)-j,min(512,s.height-i)))
        if k=='tow':
            a=(a==0)
            # The focal hole was verified to be the only zero component within 2 km.
        else:a=(a!=0)&(a!=256)
        # Only the nearest candidate in longitude on each row can minimize distance.
        for ri in np.where(a.any(axis=1))[0]:
            cols=np.flatnonzero(a[ri])+j
            xs=t.c+t.a*(cols+.5)
            yy=t.f+t.e*(i+ri+.5)
            if k=='tow':
                # Conservative removal box checked separately below.
                xs=xs[(np.abs(xs-lon)>.02)|(abs(yy-lat)>.02)]
            if not len(xs):continue
            xx=xs[np.argmin(abs(xs-lon))]
            best=min(best,(GEOD.inv(lon,lat,xx,yy)[2],float(xx),float(yy)))
    assert best[0]<32000
    return best

def run(B=2048):
    d=open_all()
    ds=d['tow']
    offset,idx,count=assemble(ds,B)
    print('enclosed',np.count_nonzero(count),'centres',count.sum(),flush=True)
    totals=overlay(d,B,offset,idx,count)
    t=ds.transform
    order=np.argsort(-totals["km2"],kind='stable')[:np.count_nonzero(count)]
    with (RESULTS/'native.csv').open('w') as f:
        writer=csv.writer(f)
        writer.writerow(['area_order','lon','lat','pixels','auv','gp','dhj','none','km2'])
        for rank,z in enumerate(order,1):
            n=count[z]
            x=t.c+t.a*(totals['x'][z]/n+.5)
            y=t.f+t.e*(totals['y'][z]/n+.5)
            row=[rank,round(x,8),round(y,8),n]+[totals[k][z] for k in ('auv','gp','dhj','none')]+[round(totals['km2'][z],8)]
            if rank<=18: print(','.join(map(str,row)))
            if n>=400:writer.writerow(row)
    print('empty centres',totals['none'].sum())
    for n in [400,4000,10000]:
        sel=count>=n
        print(n,sel.sum(),(sel&(totals['none']==count)).sum())
    lon,lat=SITES[7]
    a=ds.read(1,window=ds.window(lon-.03,lat-.03,lon+.03,lat+.03))
    labs,n=label(a==0,np.ones((3,3)))
    assert n==1 and (labs>0).sum()==count[order[6]]
    rr,cc=np.nonzero(labs)
    assert min(rr.min(),cc.min(),labs.shape[0]-rr.max(),labs.shape[1]-cc.max())>max(-.011/t.e,.011/t.a)
    for k in ['auv','tow']:
        print(k,near(d,lon,lat,k))
if __name__=='__main__': run()
