"""Extract only factual numeric fields from public Go Phoenix report outlines."""
from phoenix import PDF,HASH
from .download import get
from .terrain_grid import D,ROOT,R
import numpy as np,pandas as pd,pymupdf,hashlib,re,sys
from scipy.ndimage import gaussian_filter
from scipy.spatial.distance import cdist
from functools import lru_cache
def source():
    path=ROOT/'gp_report.pdf'
    if not path.exists():path=get('gp_report.pdf',PDF,limit=45_000_000,sha=HASH)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH
    return path
# Readings to calibrate the printed outlines of the numerals.
READ={1:('-33.66257713','94.63938237'),49:('-34.55320','093.58621'),
      51:('-35.12500','092.93000'),93:('-34.16206','094.36154'),95:('-35.22731','093.08201')}
def shape(d):
    x0,y0,x1,y1=d['rect']
    points=[p for v in d['items']for p in v[1:] if isinstance(p,tuple)and len(p)==2]
    assert points
    x,y=np.round((np.array(points)-[x0,y0])*1.6).astype(int).T
    a=np.zeros((20,14))
    a[y,x]=1
    m=gaussian_filter(a,1.).ravel()
    return m/np.linalg.norm(m)
def rows(doc,p):
    a=doc[p-1].get_cdrawings()
    def line(lo,hi,left,right):
        items=[s for s in a if s['type']=='f'and lo<s['rect'][1]<hi and left<s['rect'][0]<right and s['fill'] and max(s['fill'])<.15]
        return np.vstack([shape(s)for s in sorted(items,key=lambda t:t['rect'][0])])
    return line(99,109,130,233),line(117,128,130,233),line(99,109,556,590)
def read():
    with pymupdf.open(source())as doc:
        anchors=[];target=[]
        for page,(lat,lon) in READ.items():
            a,b,c=rows(doc,page)
            assert (len(a),len(b))==(len(lat),len(lon)),(page,len(a),len(b))
            anchors.extend([a,b]);target+=list(lat+lon)
        points=np.vstack(anchors)
        names=np.array(sorted(set(target)))
        assert len(names)==12
        def decode(z):
            distances=cdist(z,points)
            m=np.array([distances[:,np.array(target)==v].min(1) for v in names]).T
            ok=np.sort(m,axis=1)
            return ''.join(names[np.argmin(m,axis=1)]),np.max(ok[:,0]),np.min(ok[:,1]-ok[:,0])
        out=[]
        for page in range(1,len(doc)+1):
            if page in (77,78,79):
                # These pages have searchable text instead of vector letter forms.
                s=doc[page-1].get_text().splitlines()
                assert s[0]=='Classification:' and s[2]=='Latitude:' and s[4]=='Longitude:'
                out.append(dict(page=page,lat=float(s[3]),lon=float(s[5]),rating=int(s[1]),error=0.,margin=1.))
                continue
            a,b,c=map(decode,rows(doc,page))
            out.append(dict(page=page,lat=float(a[0]),lon=float(b[0]),rating=int(c[0]),error=max(v[1] for v in (a,b,c)),margin=min(v[2]for v in(a,b,c))))
        return pd.DataFrame(out)
# Page, numeric identifier, block, Z2 line and optional stated heading,
# reported range (m), array side or map direction. Manually indexed on original PDF.
# Do not assign group ranges or infer a heading when absent from these records.
INDEX="""1 2 10 1S 815 P
3 3 12 3N 570 S
5 4 12 3N 850 S
7 5 12 3N 900 S
9 6 12 1S 250 S
11 7 10 3N 140 P
13 8 10 3N 500 P
15 9 10 3N 830 S
18 10 13 3N - -
20 11 10 5S - -
22 12 10 7N - S
24 13 12 11N 294.17 S
26 14 11 11N 600 S
28 15 10 11N 700 S
31 16 12 15N - -
34 17 13 17 350 P
36 18 13 17 200 S
38 19 13 17S 900 P
41 20 13 17S 900 P
44 21 13 17S 900 P
47 22 12 19 500 S
49 23 13 2 - -
51 24 13 4 - S
53 25 12 4N 100 S
55 26 12 4N - S
57 27 11 4N 115 S
59 28 10 4 - S
61 29 10 6 - P
63 30 10 6 - S
65 31 11 6 - S
67 33 13 8N 875 S
69 34 11 8N 345 P
71 35 10 10S 915 P
73 36 11 10S 770 P
75 37 13 10S 845 S
77 38 11 18N 720 P
80 39 10 12S 655 S
82 40 11 12S 204 SE
84 41 12 20N 190 P
86 43 11 22N 400 P
88 44 10 14S 900 S
91 45 13 24N 300 P
93 46 11 26S 420 P
95 47 13 28 520 P
98 48 11 23N 950 P"""
def catalogue():
    a=read()
    assert len(a)==99 and a.margin.min()>.1
    v=[s.split()for s in INDEX.splitlines()]
    output=[]
    for j,(first,num,block,line,dist,side) in enumerate(v):
        i=int(first);k=int(v[j+1][0])-1 if j+1<len(v)else len(a)
        b=a[a.page.between(i,k)]
        assert b[['lat','lon','rating']].drop_duplicates().shape[0]==1 and len(b)==k-i+1
        r=b.iloc[0]
        assert -36<r.lat<-32 and 92<r.lon<96
        direction=line[-1] if line[-1]in 'NS'else ''
        ident=int(line.rstrip('NS'))
        ran=float(dist) if dist!='-'else np.nan
        # signed cross-track distance relative to stated line. Positive NW.
        sign={'NP':1,'NS':-1,'SP':-1,'SS':1,'SSE':-1}.get(direction+side,np.nan)
        output.append(dict(key='GP%03d'%int(num),start=i,last=k,lon=r.lon,lat=r.lat,category=int(r.rating),block=block+'A',
          line=ident,heading=direction,side=side,range_m=ran,signed_m=ran*sign,max_error=b.error.max(),min_margin=b.margin.min()))
    return pd.DataFrame(output)
if __name__=='__main__':
    q=catalogue()
    print(q.shape,q.range_m.count(),q.signed_m.count())
    q.to_csv(R/'gp_forms.csv',index=False,float_format='%.8f')
