"""Build a network-independent field guide from public GA rasters and derived results."""
from .zgrid import ll
from .gp_trials import posline,z2
from .terrain_grid import geo,dem,pix,D,R,KEYS,gc
from scipy.ndimage import map_coordinates
from shapely.geometry import shape
from grid import local,open_all,take
from pathlib import Path
from PIL import Image
from io import BytesIO
from survey_arc import ga
from contacts import arc
import base64,json,sys
import numpy as np
import pandas as pd
S=760
def encode(a,photo=False):
    f=BytesIO()
    if photo:Image.fromarray(a).save(f,format='JPEG',quality=91,optimize=True)
    else:Image.fromarray(a).save(f,format='PNG',optimize=True)
    return 'data:image/'+('jpeg'if photo else 'png')+';base64,'+base64.b64encode(f.getvalue()).decode()
def xy(v,sz):
    x,y=v
    return np.round(np.column_stack([.5+x/sz,.5-y/sz])*1000,3).tolist()
def extract(lon,lat,size,ds,name,geom=None,lines=()):
    g=local(lon,lat)
    t=(np.arange(S)+.5)/S-.5
    a,b=np.meshgrid(t*size,-t*size)
    x,y=g.transform(a,b,direction='INVERSE')
    layer=np.zeros(x.shape,'u1')
    for k in KEYS:
        v=take(ds[k],x,y)
        layer+=(v>0)&(v<256)
        if k==name:
            field=np.clip(v,0,255).astype('u1')
    # Direct grayscale. Missing pixels are tinted by a solid colour laid over the JPEG.
    sonar=encode(field,True)
    mask=np.zeros(x.shape+(4,),'u1')
    mask[field==0]=[4,27,47,255]
    coverage=np.zeros(x.shape+(3,),'u1')
    for n,rgb in enumerate([(4,27,47),(53,111,132),(123,222,193)]):
        coverage[np.minimum(layer,2)==n]=rgb
    # Relief from the original native terrain grid. Local scale and fixed hillshade.
    r,c=pix(x,y)
    z=map_coordinates(dem(),[r,c],order=1,mode='constant',cval=np.nan,prefilter=False)
    lo=np.nanmin(z);hi=np.nanmax(z)
    norm=(z-lo)/max(1,hi-lo)
    ys,xs=np.gradient(z,size/S)
    hill=np.clip((xs+ys)*1.5,-.43,.43)
    base=np.array([[15,43,72],[26,92,124],[63,147,155],[153,200,178],[235,226,182]])
    rgb=np.stack([np.interp(norm,np.linspace(0,1,5),q)for q in base.T],axis=-1)
    rgb=np.clip(rgb*(1+hill[:,:,None]),0,255)
    rgb[~np.isfinite(rgb).all(axis=-1)]=[4,27,47]
    surf=encode(rgb.astype('u1'),True)
    outlines=[]
    if geom is not None:
        for p in (geom.geoms if geom.geom_type=='MultiPolygon'else [geom]):
            for ring in [p.exterior,*p.interiors]:
                v=np.asarray(ring.coords)
                outlines.append(xy(g.transform(*v.T),size))
    else:
        # Circle marks possible field centres, not a radius for searching.
        phi=np.linspace(0,2*np.pi,101)
        outlines=[xy((100*np.sin(phi),100*np.cos(phi)),size)]
    plans=[]
    for line in lines:
        u,v=z2([lon],[lat]);az=u[0]+np.array([-size,size])
        p0,p1=xy(g.transform(*ll(az,np.full(2,posline(line)))),size)
        aa,bb=np.array(p0),np.array(p1)
        start=max((np.array([65,950])-aa)/(bb-aa))
        end=min((np.array([935,50])-aa)/(bb-aa))
        if end<=start:continue
        loc=(aa+(.72*end+.28*start)*(bb-aa)).round(2).tolist()
        plans.append([line,p0,p1,loc])
    edge=np.linspace(-.5,.5,9)*size
    xx,yy=g.transform(*np.meshgrid(edge,-edge),direction='INVERSE')
    return dict(size=size,lon=lon,lat=lat,sonar=sonar,mask=encode(mask),terrain=surf,
        coverage=encode(coverage),dlo=round(-hi),dhi=round(-lo),shapes=outlines,plan=plans,
        coords=np.stack([xx,yy],-1).round(7).tolist(),layer={'tow':'Fugro deep tow','gp':'Go Phoenix','dhj':'Dong Hai Jiu 101'}[name])
def overview(sites):
    g=local(91.5,-35.7)
    def tr(x,y):
        a,b=g.transform(np.asarray(x),np.asarray(y))
        return np.round(np.column_stack([500+a/1150,500-b/1150]),2).tolist()
    lines=[]
    for l in [ga(),arc()]:
        pts=l[(l[:,0]>82)&(l[:,0]<100)&(l[:,1]<-29)&(l[:,1]>-42)]
        pts=pts[pts[:,1].argsort()]
        lines.append(tr(*pts.T))
    return dict(arcs=lines,points=tr([s['lon']for s in sites],[s['lat']for s in sites]),
        grid=[[f'{y}°S',tr(np.arange(82.,101.),np.repeat(-y,19))] for y in range(32,41,2)])
def make(output,partial=False):
    ds=open_all()
    public={f['properties']['code']:f for f in json.load(open('results/MH370-records.geojson'))['features']}
    public['Q13']=json.load(open(R/'gp_query.geojson'))['features'][0]
    sites=[]
    def add(key,label,kind,title,body,request,outline,area,colors,layer,lines=(),metrics=None):
        if key in public:
            p=public[key]['properties'];geom=shape(public[key]['geometry'])
            lon=p.get('lon',p.get('reference_lon'));lat=p.get('lat',p.get('reference_lat'))
        else:
            lon,lat=geo(*map(int,key[1:].split('-')));geom=None
        images=extract(lon,lat,area,ds,layer,geom,lines)
        sites.append(dict(key=key,label=label,kind=kind,title=title,body=body,request=request,outline=outline,color=colors,metrics=metrics,**images))
        print(key,images['dlo'],images['dhi'],flush=True)
    add('Q13','Line 13','First records request','Did another pass cover this strip?',
        'A tracing of a lower-confidence area in the 2022 review follows the planned Go Phoenix line. Our 9 km window is a first place to check the records. All 71,163 public image centres have values. Terrain blocks none of 720 sampled paths at the assumed 150 m altitude.',
        'Obtain the original quality polygon. Check Z2L13, Z2L11, Z2L15, repeat runs and later vehicle missions. A 200 m error allowance removes the entire selection. The line number is more reliable than the box.',
        '9 km × 200 m lookup window',10800,'gold','gp',[11,13,15])
    add('S','Southern gap','Public image blank','A step in the southern blank',
        'A 43 m step on one edge lines up with a 240 m wide texture change across the blank. A single straight 150 m strip could cover at most 24.4% of the blank. This could be a processing or survey boundary.',
        'Look up Fugro 18A/19A, 22NW and adjacent lines. Compare the original multibeam and side-scan returns with the final mosaic near 37.93925°S, 87.82583°E.',
        '0.864 km² blank in the public composite',4000,'gold','tow')
    add('N','Northern gap','Public image blank','A gap near the centre of a planned line',
        'The blank spans 1.487 km² in a composite of the public images. Its reference point lies close to Z2L6. The published image alone cannot tell us whether another sensor filled it.',
        'Check the centre strip of Z2L6, its multibeam records, Z2L4 and Z2L8, and any later returns. Retire the request if the original sonar resolves the blank.',
        '1.487 km² blank in the public composite',4600,'gold','gp',[4,6,8])
    d=pd.read_csv((D if partial else R)/'precise.csv')
    def model(key,label,title,body,request,layer,lines=()):
        z=d[d.key==key].set_index('case')
        metrics=[['Unknown lines',z.loc['box','full_pct']]]
        if layer=='gp':
            metrics.extend([['Fitted plan',z.loc['gp_plan','full_pct']],['Plan ±150 m',z.loc['gp_s150','full_pct']],['Plus cross pass',z.loc['gp_s150','both_pct']]])
        else:
            metrics.extend([['Raised path',z.loc['box','envelope_pct']],['Larger field',z.loc['wide','full_pct']],['Plus cross pass',z.loc['box','both_pct']]])
        add(key,label,'Terrain experiment',title,body,request,'100 m radius for simulated field centres',4000,'mint',layer,lines,metrics)
    model('V2545-09945','Line 23','A dark patch behind steep terrain',
        'This is a strong terrain example. The reconstructed survey pattern blocks 15 of 16 local sample paths. The public image is dark too. A wider simulated field sharply reduces complete obstruction.',
        'Check Seabed Constructor vehicle missions around 28 February 2018, 22 UTC. A ship segment passed about 400 m away. The approximate 2018 coverage boundary is very close.','gp',[21,23])
    model('V3332-09522','Line 18','The planned track changes the result',
        'When the survey grid can slide freely, many synthetic fields disappear. Putting the grid on its planned lines leaves no fully hidden fields here, even in the ±150 m test.',
        'Deprioritise this site. It shows why steep terrain alone can mislead. A clear geometric path does not guarantee detection.','gp',[16,18,20])
    model('V4831-07939','Deep tow','A test of a second viewing direction',
        'The effect survives a raised vehicle path, but weakens with a wider field or a second look from another direction. The towfish path is unknown.',
        'Deprioritise this site. Applying the reconstructed Fugro plan with ±150 m shift removed complete obstruction in 8,192 fresh compact layouts.','tow')
    model('V6873-05420','Southern slope','Height matters on this slope',
        'A constant height above steep terrain creates a strong simulated obstruction. A vehicle path raised to clear nearby ridges changes the result sharply.',
        'An underwater-vehicle image lies within about 260 m. Verify its actual footprint before drawing conclusions.','tow')
    root=D if partial else R
    stress=pd.read_csv(root/'tow_stress.csv').set_index(['key','case'])
    tx=pd.read_csv(root/'tow_texture.csv').set_index('key')
    def tow_site(key,label,title,body,request):
        z=stress.loc[key]
        metrics=[['Fitted lines',z.loc['fitted','full_pct']],['Larger field',z.loc['wide','full_pct']],['Plus cross pass',z.loc['fitted','both_pct']],['Plus infill',z.loc['interleave','both_pct']]]
        add(key,label,'Inferred Fugro line',title,body,request,'100 m radius for simulated field centres',4000,'gold','tow',metrics=metrics)
        a=sites[-1];ang=gc()[int(key[1:5]),3];m=tx.loc[key,'plan']
        for offset,tag in [(m,label),(m+850,'Infill?')]:
            along=np.array([-4000,4000,650])
            u=along*np.sin(ang)+offset*np.cos(ang)
            v=along*np.cos(ang)-offset*np.sin(ang)
            points=xy((u,v),4000)
            a['plan'].append([tag,*points])
    tow_site('V5448-06589','17NW','A possible shadow behind a ridge',
        'The fitted 17NW line puts a ridge in the way. Looking from the other side clears the centre. The inferred line and a texture stripe agree to about 30 m, but the stripe is ambiguous. No separate sonar product appears within 1.5 km of this point.',
        'Check Fugro block 16A, lines 16NW–18NW, original track, altitude, outer returns and later missions. “Infill?” marks a hypothetical second view. A confirmed usable view from that side would weaken this lead.')
    tow_site('V5109-06856','24NW','Does a second view clear this slope?',
        'This is another possible obstruction, farther from the reference arcs. The nominal survey and an image stripe differ by about 90 m. Estimates from the two ends of the image disagree by 375 m.',
        'Look for 23NW–25NW and outer survey blocks. Check measured tracks, shadow flags and reruns. “Infill?” marks an illustrative extra pass. A second view may already exist in the same product.')
    sites[:]=[sites[k]for k in [0,7,1,2,3,4,8,5,6]]
    for f in ds.values():f.close()
    data=json.dumps(dict(sites=sites,region=overview(sites)),separators=(',',':'),allow_nan=False)
    html=Path('search/viewer.html').read_text().replace('/*INSERT_DATA*/',data)
    output.write_text(html)
    print(output,output.stat().st_size)
if __name__=='__main__':make(Path(sys.argv[1]),'--partial'in sys.argv)
