"""Compare the Argo survey index with the surviving source cells around Howland."""
from collections import Counter
import numpy as np
from shapely.geometry import LineString,Point,box
from scipy.spatial import cKDTree
from sources_map import coordinates,geo,H,ROT,survey_lines,BOXES


def data():
    xy,old,z=coordinates()
    sb=geo(xy+[360,0],True)@ROT.T
    line=dict(survey_lines())['NOVA01AR']
    q=sb[(old==51634)&(z==51634)]
    q=q[q[:,0].argsort()]
    return sb,z,q,line


def analyze(sb,z,q,line):
    # NOAA marine geophysical holdings 1978 PDF p.84 identifies NOVA01AR
    # with data centre file 15010048. SRTM15+ 2.4 assigns it SID 51634.
    for lo,hi in [(55,100),(-10,20)]:
        p=q[(q[:,0]>=lo)&(q[:,0]<=hi)]
        d=np.array([line.distance(Point(a)) for a in p])
        print('s',lo,hi,'n',len(p),'median and max offsets from index NM',np.round([np.median(d),d.max()],3))
    p=q[(q[:,0]>=55)&(q[:,0]<=100)]
    steps=np.linalg.norm(np.diff(p,axis=0),axis=1)
    j=steps.argmax()
    cut=p[j:j+2]
    print('largest gap NM',steps.max().round(3),'joining',cut.round(3))
    g=LineString(cut)
    print('if straight, A clearance, B intersection NM',
          np.round([g.distance(box(80,-20,90,-10)),g.intersection(box(70,-30,80,-20)).length],3))
    # Geographic cells have a quarter-nautical-mile pitch. Use 10000
    # midpoints along this chord, count unique nearest centres as well.
    a=(np.arange(10000)+.5)/10000
    t=cut[0]+a[:,None]*(cut[1]-cut[0])
    i=cKDTree(sb).query(t)[1]
    print('nearest cell IDs along chord',Counter(map(int,z[i])))
    print('unique centres',Counter(map(int,z[np.unique(i)])))
    for k,(s,b,h) in BOXES.items():
        if k not in ('E','E2'):continue
        g=box(s-h,b-h,s+h,b+h)
        points=q[(np.abs(q-[s,b])<=h).all(1)]
        d=np.array([line.distance(Point(a)) for a in points])
        print(k,'Argo cell centres',len(d),'median, max distance to index',np.round([np.median(d),d.max()],3))


if __name__=='__main__':
    analyze(*data())
