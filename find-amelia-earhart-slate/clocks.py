"""Check the time convention of the anonymous ship-drift positions using repeated matches."""
from collections import Counter, defaultdict
from datetime import date
from itertools import groupby
import gzip
import numpy as np
from scipy.spatial import cKDTree
from ships import inv, slab, fetch, POINT, closest, G, M

def reports():
    rows=[]
    for m in range(1,13):
        with gzip.open(fetch(f'ocean{m:02}.gz'),'rt',encoding='latin1') as f:
            for line in f:
                if not line.startswith('1937') or not line[34:43].strip():
                    continue
                if not all(line[i:j].strip() for i,j in [(6,8),(8,12),(12,17),(17,23),(118,121)]):
                    continue
                y,x=int(line[12:17])/100,int(line[17:23])/100%360
                if 149<x<226 and -39<y<31:
                    assert line[108:112]==' 165'
                    rows.append((y,x,m,int(line[6:8]),int(line[8:12])/100,
                                 int(line[118:121]),line[34:43].strip()))
    return rows


def day(m,d):
    base=np.array([0]+[date(1937,i,1).timetuple().tm_yday-1 for i in range(1,13)])
    return base[m.astype(int)]+d


def pairs():
    z=np.concatenate([slab(i) for i in (11,12,28,29,32,33)])
    z=z[(z[:,3]==37)&(z[:,4]>0)&(z[:,0]>=-38)&(z[:,7]==0)&(z[:,1]>=150)&(z[:,1]<=225)]
    rows=reports()
    w=np.array([r[:6] for r in rows])
    print('NODC type 0 and nearby ICOADS rows',len(z),len(w))
    dz=day(z[:,2],z[:,4])
    tw=day(w[:,2],w[:,3])*24+w[:,4]+((w[:,1]+180)%360-180)/15
    # 0.40 degrees in Euclidean lon/lat covers 15 NM even at latitude 38.
    # No time is inferred until the spatial pairs have been formed.
    tree=cKDTree(w[:,:2])
    i,j=np.array([(i,j) for i,idx in enumerate(tree.query_ball_point(z[:,:2],.40))
                  for j in idx if abs(dz[i]*24-tw[j])<=78],int).T
    dist=inv(z[i,:2],w[j,:2])[0]
    by=defaultdict(list)
    for k,(u,v) in enumerate(zip(i,j)):
        if dist[k]<=15:
            by[(rows[v][5:],dz[u])].append(k)
    times=defaultdict(list)
    for wrow,wtime in zip(rows,tw):
        times[wrow[5:]].append(wtime)
    out=[]
    for (key,d),lst in by.items():
        for k in lst:
            for q in by.get((key,d+1),[]):
                u,v=i[k],j[k]
                h,l=i[q],j[q]
                if not 21<=tw[l]-tw[v]<=27:
                    continue
                if (z[u,1]<180)!=(z[h,1]<180):
                    continue
                leg,az=inv(z[u,:2],z[h,:2])
                if not 140<leg<550:
                    continue
                lag=(tw[v]-d*24+tw[l]-(d+1)*24)/2
                # Are there actually two epochs per weather day to choose from?
                # Require extra reports at the same 12-hour offset on both days.
                available=np.array(times[key])
                dual=any(all(np.min(abs(available-tw[hit]-delta))<=2
                             for hit in (v,l)) for delta in [-12,12])
                out.append((*key,d,max(dist[k],dist[q]),lag,'E' if z[h,1]>z[u,1] else 'W',
                            int(u),int(h),round(float(leg),2),round(float(az),1),dual))
    return out


def bins(rows):
    return sorted(Counter(round(v[4]/12)*12 for v in rows).items())


def main():
    result=pairs()
    for radius in [7,10,15]:
        print('Radius',radius,'NM')
        for group in [(705,706),(118,),(203,)]:
            data=[x for x in result if x[0] in group and x[3]<=radius]
            print('Decks',group,'pairs',len(data),'distinct IDs',len(set(v[1] for v in data)),
                  'lags h',bins(data))
            if group!=(705,706):continue
            # Select by maximum geographical miss alone within an ID.
            best=[min(v,key=lambda u:u[3]) for k,v in groupby(sorted(data,key=lambda x:x[1]),key=lambda x:x[1])]
            print('best spatial pair per ID',bins(best))
            for name,cond in [('eastbound',lambda v:v[5]=='E'),
                              ('westbound',lambda v:v[5]=='W'),
                              ('June and July',lambda v:152<=v[2]<=211),
                              ('US prefix',lambda v:v[1].startswith('US')),
                              ('both phases available',lambda v:v[-1]),
                              ('deck 705',lambda v:v[0]==705)]:
                part=[v for v in data if cond(v)]
                print(name,len(part),'IDs',len(set(v[1] for v in part)),bins(part))
            if radius==10:
                print('hours from local midnight, percentiles 5/50/95',
                      np.round(np.percentile([v[4] for v in data],[5,50,95]),2))
                for row in sorted(data,key=lambda v:v[3])[:4]+[x for x in data if x[-1]][:3]:
                    print('deck, ID, day-of-year, worse miss NM, mean lag h, direction',
                          *row[:2],int(row[2]),round(row[3],2),round(row[4],2),row[5])
    b=slab(12)[7484,:2]
    # Fixed 48 h or interpolate between TWO local midnights.
    u0=(360-POINT[1])/15
    u1=48+(360-b[1])/15
    for pt,name in [(G,'Gardner'),(M,'McKean')]:
        frac,p,d=closest(POINT,b,pt)
        print(name,'closest NM',round(d,2))
        for phase in [0,12]:
            gmt=u0+phase+frac*(u1-u0)
            solar=gmt-(360-p[1])/15
            print('phase',phase,'July UTC day',int(gmt//24)+7,'decimal hr',round(gmt%24,2),
                  'local mean solar hour',round(solar%24,2))


if __name__=='__main__':
    main()
