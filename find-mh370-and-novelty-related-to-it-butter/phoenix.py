"""Independent graticule recovery for the eight Go Phoenix charts in Wonder R22."""
from contacts import public
import csv
import numpy as np, requests
from scipy.signal import find_peaks
from scipy.stats import theilslopes
from grid import ROOT,RESULTS,SITES,verify,GEOD
from stripcheck import P,BACK
from evidence import export
PDF='https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf'
HASH='69afabf4698c292b462bc6b730f0cc84203d17cd0b1b7ea048bf2abadf8422df'
# Only text transcriptions from R22 (Cobalt), no intersection coordinates.
# Page, western minute E, north minute S, line at first long red ridge.
LABELS={52:(92*60+55,35*60+7,4),54:(93*60+50,34*60+21,2),56:(93*60+59,34*60+14,2),
        58:(94*60+5,34*60+8,2),60:(95*60+13,33*60+11,2),62:(95*60+34,32*60+54,4),
        64:(95*60+30,32*60+57,2),66:(94*60+14,34*60+1,2)}
def panels():
    import pymupdf
    p=ROOT/'gp_report.pdf'
    ROOT.mkdir(exist_ok=True)
    if not p.exists():
        r=requests.get(PDF,timeout=150)
        r.raise_for_status()
        p.write_bytes(r.content)
    verify(p,HASH)
    with pymupdf.open(p) as d:
        for pn in LABELS:
            ix,=[r[0] for r in d[pn-1].get_images()if r[2:4]==(800,600)]
            img=pymupdf.Pixmap(d,ix)
            yield pn,np.frombuffer(img.samples,dtype=np.uint8).reshape(600,800,3).astype(int)
def gridlines(mask,n):
    # For each roughly vertical stroke estimate x(y) with iterative trimming.
    high=mask.sum(axis=0)
    high[:12]=high[-12:]=0
    peaks=find_peaks(high,distance=180,height=25)[0]
    seeds=sorted(peaks[np.argsort(high[peaks])[-n:]])
    if len(seeds)!=n:raise ValueError(seeds)
    y,x=np.where(mask)
    out=[]
    for v in seeds:
        h=np.array([0.,v])
        for cut in [22,9,4,2,1.5]:
            use=abs(x-np.polyval(h,y))<=cut
            if use.sum()<80:raise ValueError('too little blue ink')
            h=np.polyfit(y[use],x[use],1)
        out.append(h)
    return out
def fit(pn,img):
    r,g,b=img.transpose(2,0,1)
    blue=(b>np.maximum(r,g)+35)&(r<85)
    blue[:8]=blue[-8:]=False
    blue[:,:8]=blue[:,-8:]=False
    east=gridlines(blue,3)
    north=gridlines(blue.T,2)
    west,top,small=LABELS[pn]
    pix=[];ground=[]
    for j,(a,b0) in enumerate(north):
        for i,(m,n) in enumerate(east):
            x=(m*b0+n)/(1-m*a)
            y=a*x+b0
            pix.append([x,y,1])
            ground.append(P.transform((west+i)/60,-(top+j)/60))
    tr=np.linalg.pinv(pix)@ground
    residual=np.linalg.norm(pix@tr-ground,axis=1)
    assert residual.max()<13,(pn,pix,residual)
    y,x=np.where((r>np.maximum(g,b)+28)&(g<145))
    hits=np.bincount(x+y)
    bins=find_peaks(hits,distance=160,height=20)[0]
    lines={}
    for k,seed in enumerate(bins):
        # Use the componentwise median of the red ink in map coordinates
        # rotated into chart-aligned axes to suppress labels and other marks.
        use=abs(x+y-seed)<15
        xy=np.c_[x[use],y[use],np.ones(use.sum())]@tr
        mat=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
        mark=np.median(xy@mat,axis=0)@mat.T
        lines[small+k*2]=mark
    return tr,lines,residual
def recover():
    points={k:[] for k in [4,6,8]}
    rows=[]
    for pn,img in panels():
        tr,marks,res=fit(pn,img)
        for ln in points:
            if ln not in marks:continue
            x,y=marks[ln]
            points[ln].append((x,y))
            rows.append(dict(page=pn,line=ln,east_m=round(x,3),north_m=round(y,3),worst_grid_m=round(res.max(),3)))
    export('phoenix_marks',rows)
    target=np.array(P.transform(*SITES[6]))
    rows=[]
    models={}
    for ln,pt in points.items():
        pt=np.array(pt)
        x,y=(pt-target).T
        for k in range(-1,len(x)):
            ok=np.arange(len(x))!=k
            if ok.sum()<2:continue
            slope=theilslopes(y[ok],x[ok])[0]
            intercept=np.median(y[ok]-slope*x[ok])
            ne=np.array([1.,slope])/np.hypot(1.,slope)
            nw=np.array([-ne[1],ne[0]])
            displacement=-intercept*nw[1]
            err=(pt-target)@nw+displacement
            if k<0:
                models[ln]=(target-nw*displacement,ne,nw)
            rows.append(dict(line=ln,panels=ok.sum(),omit_index=k,nw_m=round(displacement,3),
                max_error_m=round(abs(err[ok]).max(),3),bearing_deg=round(np.degrees(np.arctan2(*ne)),6)))
            if k<0:print(rows[-1])
    export('phoenix_fit',rows)
    print('Z2L6 range',min(r['nw_m']for r in rows if r['line']==6),max(r['nw_m']for r in rows if r['line']==6))
    return models
def rects(model):
    origin,ne,nw=model
    src='https://raw.githubusercontent.com/byrohan/wonder/a167e159114c8bd176ea09ca8b575bf5c9a56e71/find-mh370-and-novelty-related-to-it/results/rectangles.csv'
    p=public('r15.csv',src,'46d0b50f83ff743775dc5b3b4ced15bbf7cdadc6e26d14671c304e3a0f0f5b76')
    rows=[]
    with p.open() as fp:
        for rec in csv.DictReader(fp):
            x,y=float(rec['lon']),float(rec['lat'])
            v=P.transform(x,y)-origin
            rows.append(dict(id=int(rec['rank']),lon=x,lat=y,along_m=round(v@ne,3),nw_m=round(v@nw,3)))
    print('R15 max',max(abs(v['nw_m'])for v in rows))
    export('phoenix_rects',rows)
if __name__=='__main__':rects(recover()[6])
