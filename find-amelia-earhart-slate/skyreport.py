"""Analyze the night runs. Window coordinates are chart s, b in NM."""
import argparse,csv
import numpy as np
from course_run import AREAS,FORECASTS,LOC,LO
from sea import ROT,H


def read(first=0,count=12,n=20000,light=False):
    area=LOC/f'n{n}_{int(light)}'
    stats=[]
    for i in range(first,first+count):
        with np.load(area/f'{i}.npz') as f:
            if i==first:
                names=f['names'].tolist();fields=f['fields'].tolist()
                avg=np.zeros_like(f['h'],dtype=float)
            assert names==f['names'].tolist() and fields==f['fields'].tolist()
            a=f['h'].astype(float)
            b=f['values']
            assert np.isfinite(a).all() and np.isfinite(b).all() and a.min()>=0
            assert a.sum((1,2)).max()<=1+1.e-6
            for name,(s,r) in AREAS.items():
                if name in ('A','NWsmall','Bsmall','S10') or s%2 or r%2:continue
                x,y=([s,r]-LO)//2
                test=a[:,x-5:x+5,y-5:y+5].sum((1,2))
                np.testing.assert_allclose(test,b[:,:,:,fields.index(name)].mean((0,2)),atol=2.e-8)
            avg+=a/count
            stats.append(b.transpose(1,0,2,3))
    # seed x scenario x forecast/chart x ship x statistic
    return names,fields,np.stack(stats),avg


def sweep(a,width=20):
    assert width%2==0
    r=width//2
    c=np.pad(a,((0,0),(1,0),(1,0))).cumsum(1).cumsum(2)
    return c[:,r:,r:]+c[:,:-r,:-r]-c[:,r:,:-r]-c[:,:-r,r:]


def peak(a,w=20):
    ix=np.unravel_index(np.argmax(a),a.shape)
    return tuple(int(q) for q in LO+w//2+2*np.array(ix)),float(a[ix])


def robust(a,ix,w=20):
    c=a[ix]
    d=c/c.max((1,2))[:,None,None]
    least=d.min(0)
    j=np.unravel_index(least.argmax(),least.shape)
    v=c[:,j[0],j[1]]
    loc,rel=peak(least,w)
    return loc,rel,v.min(),v.max()


def coordinates(loc):
    lon,lat=H+loc@ROT/60
    return lat,(lon+180)%360-180


def display(names,fields,v,m,out=None):
    a=sweep(m)
    small=sweep(m,10)
    p=v.mean((0,2,3))
    base=v.mean((2,3))
    print('seeds,rows,groups,ships,fields',v.shape)
    print('max postwind, approach clip, min raw ESS, min mean ESS',
          v[...,fields.index('clip')].max(),v[...,fields.index('upto19')].max(),
          v[...,-1].min(),p[:,-1].min())
    head=['name','s20','b20','max20','s10','b10','max10','grid','seed_sd_S_minus_G','seeds_G','seeds_E','seeds_S']
    rows=[]
    for i,name in enumerate(names):
        (x,y),mass=peak(a[i])
        (u,w),sub=peak(small[i],10)
        ix=np.argmax(base[:,i,:3],axis=1)
        counts=np.bincount(ix,minlength=3)
        ds=base[:,i,2]-base[:,i,0]
        unc=ds.std(ddof=1 if len(ds)>1 else 0)
        row=[name,x,y,mass,u,w,sub,m[i].sum(),unc,*counts,*p[i]]
        rows.append(row)
        print(name,'GES',np.round(100*p[i,:3],3).tolist(),'seeds',counts.tolist(),
              'peak',(x,y),round(mass*100,3),'small',(u,w),round(sub*100,3),
              'passed %',round(p[i,fields.index('mass')]*100,3),'mean bank min',
              round(p[i,fields.index('bank')],2),'n-first',round(p[i,fields.index('northfirst')],3))
    if out:
        with open(out,'w',newline='') as f:
            writer=csv.writer(f)
            writer.writerow(head+fields)
            writer.writerows(rows)
    print('Leaders use fixed G E S. Scenarios are sensitivity checks, not votes.')
    for law in ['emp','fine','both']:
        for title,active in [('level',['level']),('near',['near']),('plan',['plan']),
                      ('variable',['level','near','grow','plan','local','nearlocal']),
                      ('directed',['north','south']),
                      ('varied',['level','near','north','south','local','nearlocal','grow','plan','single','firstlong']),
                      ('all',None)]:
            ix=[i for i,k in enumerate(names) if (law=='both' or k.split('_')[1]==law)
                and (active is None or k.split('_')[2] in active)]
            if not ix:continue
            leaders=np.bincount(np.argmax(p[ix,:3],axis=1),minlength=3)
            loc,rel,s,t=robust(a,ix)
            print('robust',law,title,len(ix),'leaders',leaders.tolist(),'20 NM',loc,
                  'relative min and abs range %',np.round(100*np.array([rel,s,t]),3).tolist())
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--light',action='store_true')
    p.add_argument('--csv')
    k=p.parse_args()
    display(*read(k.first,k.count,k.n,k.light),k.csv)
