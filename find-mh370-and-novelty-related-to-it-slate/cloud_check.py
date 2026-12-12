"""Offline count and selection checks. Only the Python standard library is required."""
import csv
import math
from collections import defaultdict
from pathlib import Path

R=Path(__file__).parent/'results'
ITEMS=('glob_e','glob_w','g12_e','g12_w')


def read(name):
    with (R/(name+'.csv')).open() as f:yield from csv.DictReader(f)


def key(r):
    return int(r['depth']),float(r['rms_km']),r['law']


def measure(v,m):
    return min(v) if m=='minimum' else math.sqrt(min(v[0]*v[1],v[2]*v[3]))


def counts(row,n):
    v=tuple(int(row[k]) for k in ITEMS)
    assert min(v)>=0 and max(v)<=n
    return v


def verify(data,results,extended):
    starts=list(read('starts'))
    assert len(starts)==1205
    n=8192 if extended else 4096
    grid=defaultdict(dict)
    for row in read(data):
        k=(key(row),int(row.get('tolerance_km',50)))
        loc=row if extended else starts[int(row['site'])]
        ix=float(loc['south']),int(loc['offset_nm'])
        assert ix not in grid[k]
        grid[k][ix]=counts(row,n)
    assert len(grid)==(8 if extended else 48)
    assert all(len(g)==(1296 if extended else 1205) for g in grid.values())
    hit=defaultdict(list)
    recorded=0
    for row in read(results):
        m=row['metric']
        region=row.get('region','base')
        k=key(row)
        tol=int(row.get('tolerance_km',50))
        shift=int(row.get('shift_km',0))
        peak=float(row['value' if extended else 'maximum'])
        if peak:
            v=tuple(map(int,row['counts' if extended else 'at_peak'].split(',')))
            assert abs(measure(v,m)/n-peak)<6e-8
        if shift:continue
        g=grid[k,tol]
        values={i:measure(b,m) for i,b in g.items() if region=='large' or abs(i[1])<=20}
        top=max(values.values())
        assert abs(top/n-peak)<6e-8
        half=sum(a>=top/2 for a in values.values()) if top else 0
        assert half==int(row['half' if extended else 'half_max'])
        if top:
            i=float(row['lat_ref' if extended else 'south']),int(float(row['offset_nm']))
            assert values[i]==top and g[i]==v
            if k[2] in ('mixed','wide') and tol==50:hit[region,m].append(i[1])
        if not extended:
            assert abs(float(row['example'])-measure(g[29.7,0],m)/n)<6e-8
        recorded+=1
    assert recorded==(32 if extended else 96)
    for m in ('minimum','geometric'):assert hit['base',m]==[-20]*8
    print(data,'verified',recorded,'unshifted peaks. Offsets at 50 km',dict(hit))


def confirm():
    chosen={}
    for row in read('wider'):
        if row['metric']=='minimum':
            chosen[row['region'],key(row),int(row['shift_km'])]=row
    ranks=defaultdict(dict)
    for row in read('cloud_confirm'):
        region=row['region']
        k=key(row)
        shift=int(row['shift_km'])
        c=chosen[region,k,shift]
        assert all(float(row[i])==float(c[i]) for i in ('lat_ref','offset_nm'))
        assert abs(float(row['selection'])-float(c['value']))<1e-8
        n=int(row['n'])
        assert n==65536
        v=min(counts(row,n))/n
        assert abs(v-float(row['validation']))<6e-9
        ranks[region,k][shift]=v
    assert len(ranks)==16
    for r in read('restricted'):
        assert int(r['min_shift'])<=-20 and int(r['max_shift'])>=80
    for region in ['base','large']:
        cases=[r for (a,k),r in ranks.items() if a==region]
        assert len(cases)==8 and all(len(r)==6 for r in cases)
        print(region,'number improving out of eight, by shift',
              {j:sum(r[j]>r[0] for r in cases) for j in (-20,20,40,60,80)})
        print('improving shifts per case',sorted(sum(x>r[0] for x in r.values()) for r in cases))

    verified=defaultdict(int)
    for row in read('cloud_intervals'):
        region,k,j=row['region'],key(row),int(row['shift_km'])
        lo,hi,lo0,hi0=map(float,(row['lo'],row['hi'],row['lo_actual'],row['hi_actual']))
        assert lo<=ranks[region,k][j]<=hi and lo0<=ranks[region,k][0]<=hi0
        assert int(row['clear'])==int(lo>hi0)-int(hi<lo0)
        verified[region,j]+=int(lo>hi0)
    assert [verified['large',j] for j in (20,40,60,80)]==[4,7,8,8]
    print('Separated Monte Carlo intervals, control higher',dict(verified))


if __name__=='__main__':
    verify('cloud_counts','cloud_summary',False)
    verify('wider_counts','wider',True)
    confirm()
