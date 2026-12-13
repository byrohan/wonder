"""Replay exactly the same displacement records at different release points.

The common catalogue is selected only at +131 NM. This is a sensitivity
check on differing samples, not an assumption of spatial uniformity.
"""
import numpy as np
from fleet_trials import Fleet,SHIP,REF_XY,LINE,NORMAL,NODES,Launches,Region,air,LEVELS
from moving_line import sample,FLIGHTS
import shapely as shp


def pct(v):
    return np.round(np.asarray(v)*100,2).tolist()


def classify(fleet,p):
    d=fleet.fast(p)
    byship=d[:,:len(SHIP)]<=7
    byflight=[]
    for key,poly,t,mid in FLIGHTS:
        xy=sample(p,mid)[:,0]
        byflight.append(shp.contains_xy(poly,*xy.T))
    byflight=np.array(byflight).T
    anyair=byflight.any(axis=1)
    sea=byship.any(axis=1)
    early=d[:,-2]<=7
    assert np.all(~early|sea)
    hit=sea|anyair
    val=np.stack([hit,early,sea,anyair,sea&anyair,sea&~early&~anyair],axis=1)
    return val, np.hstack((byship,byflight))


def detail(fleet,setup):
    anchor=REF_XY+131.*LINE
    p,groups,years,n=setup.cohort(anchor)
    weight,_=groups['all']
    start=groups['closest'][1]
    count=np.diff(np.r_[start,len(p)])
    assert len(start)==n and np.allclose(weight,1./np.repeat(count,count))
    def mean(v):
        return np.average(v,weights=weight,axis=0)
    z,by=classify(fleet,p)
    check=fleet.evaluate(p)
    assert np.all(z[:,0]==check[:,LEVELS.index('day_nominal')])
    # Unlike the grid's wider variant, R47 enlarges the flight areas too.
    ships=fleet.fast(p)[:,len(SHIP):2*len(SHIP)]
    near=np.any(ships<=[17 if s=='SWAN' else 10 for s in SHIP],axis=1)
    plane=np.zeros(len(p),bool)
    for key,poly,t,mid in FLIGHTS:
        plane|=shp.distance(shp.linestrings(sample(p,t)),poly)<=3.
    total=plane|near
    assert np.all(total>=check[:,LEVELS.index('any_broad')])
    print('Exact R47 margins / closest choice',pct([mean(total),total[start].mean()]))
    print('Number of buoys with any opportunity',int(sum(np.add.reduceat(total.astype(int),start)>0)))
    avg=mean(z)
    print('windows, IDs, years',len(p),n,len(np.unique(years)))
    print('daylight or flight / early / daylight / flight / both / sea only beyond early',pct(avg))
    print('by ship and by flight, all contributions and exclusive contributions')
    unique=by.sum(axis=1)==1
    for label,x,y in zip(SHIP+[r[0] for r in FLIGHTS],mean(by),mean(by&unique[:,None])):
        if x>0:
            print(label,pct([x,y]))
    counts=np.add.reduceat(z[:,0].astype(int),start)
    print('IDs no / sometimes / all hits',int(sum(counts==0)),
          int(sum((counts>0)&(counts<count))),int(sum(counts==count)))
    print('fraction windows, ignoring ID',pct(z[:,0].mean()))
    print('nearest qualifying start per ID',pct(z[start,0].mean()))
    assert np.isclose((counts/count).mean(),avg[0])
    # Remove a full calendar year of starts, recomputing weights from scratch.
    def remove(y,outcome):
        keep=years!=y
        sizes=np.add.reduceat(keep.astype(int),start)
        total=np.add.reduceat((keep&outcome).astype(int),start)
        return np.mean(total[sizes>0]/sizes[sizes>0])
    jack=[remove(y,z[:,0]) for y in np.unique(years)]
    print('drop any year, min/max',pct([min(jack),max(jack)]))
    print('Paired cohort. Axis, offset, opportunities %, paired change vs +131, losses and gains')
    for k in [-1,1]:
        for off in [0,-11,11]:
            for a in [70,90,110,120,130,131,140,143,150,160,180,200]:
                if off!=0 and a!=131:
                    continue
                if k<0 and (off!=0 or a not in (110,131,143)):
                    continue
                positions=p+(k*a-131)*LINE+off*NORMAL
                q=classify(fleet,positions)[0][:,0]
                loss=mean(z[:,0]&~q)
                gain=mean(q&~z[:,0])
                assert abs(gain-loss-(mean(q)-avg[0]))<1.e-8
                print(k*a,off,pct([mean(q),mean(q)-avg[0],loss,gain]))


if __name__=='__main__':
    fleet=Fleet().prepare()
    reg=Region()
    for season in ('jja','all'):
        detail(fleet,Launches(reg,season,90))
