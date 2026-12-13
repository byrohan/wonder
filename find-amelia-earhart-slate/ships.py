"""Investigate the anonymous drift report near Gardner. (latitude, longitude) throughout."""
from functools import lru_cache
from itertools import pairwise
import re
import numpy as np
from pyproj import Geod
import pymupdf
from sources import fetch

EARTH = Geod(ellps="WGS84")
G = np.array([-4.675,185.483])  # R15 comparison point
M = np.array([-(3+35.8/60),360-174-7.4/60])
H = np.array([.8067,183.3833])
POINT = np.array([-5.85,184.05])


def inv(a,b):
    """Return length in nautical miles and forward heading at start."""
    a,b = np.broadcast_arrays(a,b)
    az,_,d = EARTH.inv(a[...,1],a[...,0],b[...,1],b[...,0])
    return np.asarray(d)/1852, np.asarray(az)%360


def closest(a,b,p):
    d,az = inv(a,b)
    def along(t):
        x,y,_ = EARTH.fwd(a[1],a[0],float(az),float(d)*1852*t)
        return np.array([y,x%360])
    # Only short segments away from the antipode are used here.
    l,r = 0.,1.
    for _ in range(60):
        u,v = (2*l+r)/3,(l+2*r)/3
        if inv(along(u),p)[0] < inv(along(v),p)[0]:
            r=v
        else:
            l=u
    t=(l+r)/2
    return t,along(t),float(inv(along(t),p)[0])


@lru_cache(None)
def slab(i):
    a = np.loadtxt(fetch(f'nodc/{i}.dat'))
    a[:,1] %= 360
    # Append file and 1-based line number.
    return np.c_[a,np.full(len(a),i),np.arange(1,len(a)+1)]


def cards():
    a = np.concatenate([slab(i) for i in (12,29,33,34,35)])
    return a[(a[:,2]==7)&(a[:,3]==37)&(a[:,4]>0)]


def row_text(r):
    y,x,m,year,day,v,b,code,i,j=r
    return (f'{int(i)}:{int(j)}  July {day:2.0f}   {y:6.2f} {x:6.2f} E  '
            f'{v:.2f} kt {b:03.0f}   source {code:.0f}')


def nav(ship):
    """Read Jacobson Greenwich track including interpolated points."""
    def dm(field):
        return (-1 if '-' in field else 1)*(abs(int(field[:4]))+abs(float(field[4:]))/60)
    table={}
    with pymupdf.open(fetch('nav/'+ship+'.pdf')) as doc:
        for p in doc:
            for s in p.get_text().splitlines():
                m=re.match(r'^ (\d\d) 07 1937 [ *](\d\d)(\d\d)',s)
                if not m or not s[17:27].strip():
                    continue
                day,h,mi=map(int,m.groups())
                table[day*24+h+mi/60]=[dm(s[17:27]),dm(s[27:37])%360]
    return np.array([[t,*table[t]] for t in sorted(table)])


def ship_test():
    print('Minimum WGS84 distances to the card, July days GMT, one-minute mesh')
    for k in ['ONTARIO','SWAN','ITASCA','COLORADO']:
        t,y,x=nav(k).T
        assert t[0]<=6*24 and t[-1]>=9*24
        for days in [(7,8),(6,9)]:
            lo,hi=np.array(days)*24
            it=np.arange(lo*60,hi*60+1)/60
            pos=np.array([np.interp(it,t,w) for w in [y,x]]).T
            d=inv(pos,POINT)[0]
            # The nearest grid time is <=30 seconds away. Bound speed on
            # the interpolation using 61 NM/degree for either WGS84 axis.
            speed=61*np.hypot(np.diff(y),np.diff(x))/np.diff(t)
            v=speed[(t[:-1]<=hi)&(t[1:]>=lo)].max()
            print(f'{k:10s} {days}  {d.min():7.2f} NM   min time {it[d.argmin()]/24:.4f}'
                  f'   mesh bound {v/120:.3f} NM')


def chains(anchor,pool,days,vlo=6.,vhi=18.,dv=3.,turn=15.):
    """Enumerate every continuation from one fixed starting report."""
    seq=[([anchor],None,None)]
    for day in days:
        rows=pool[pool[:,4]==day]
        out=[]
        for track,v0,b0 in seq:
            last=track[-1]
            d,b=inv(last[:2],rows[:,:2])
            v=d/(24*(day-last[4]))
            ok=(vlo<=v)&(v<=vhi)
            if v0 is not None:
                ok &= (abs(v-v0)<=dv)&(abs((b-b0+180)%360-180)<=turn)
            for j in np.flatnonzero(ok):
                out.append((track+[rows[j]],v[j],b[j]))
        seq=out
        if not seq:
            break
    return [np.array(s[0]) for s in seq]


def main():
    a=cards()
    early=a[(a[:,4]>=2)&(a[:,4]<=9)]
    print('2-9 July date codes, rows',len(early))
    for name,p in [('Gardner',G),('Howland',H)]:
        d=inv(early[:,:2],p)[0]
        print(name,'within 300 NM',sum(d<=300))
        for i in np.argsort(d)[:3]:
            print(f'{d[i]:7.2f} NM',row_text(early[i]))
    ship_test()
    anchor=slab(12)[2691]
    assert np.allclose(anchor[:5],[*POINT,7,37,7])
    pool=a[a[:,7]==0]
    for candidates in [pool,a]:
        for args in [(6,18,3,15),(4,22,5,25),(0,25,10,60)]:
            print('rows',len(candidates),'thresholds',args,'prefix counts',[
                len(chains(anchor,candidates,range(9,stop),*args)) for stop in range(10,15)])
    one,=chains(anchor,pool,range(9,14))
    for row in one:
        print(row_text(row))
    for u,w in pairwise(one):
        length,az=inv(u[:2],w[:2])
        print(int(u[4]),int(w[4]),'NM, kt, heading',np.round([length,length/(24*(w[4]-u[4])),az],3))
    for n in range(2,6):
        train=one[1:n+1]
        coef=np.polyfit(train[:,4],train[:,:2],1)
        guess=coef[0]*7+coef[1]
        print('backcast from July 9 to',n+8,guess.round(4),'error NM',round(float(inv(guess,POINT)[0]),3))
    for name,p in [('Gardner',G),('McKean',M),('Howland',H)]:
        f,q,d=closest(POINT,one[1,:2],p)
        print(name,'WGS84',q.round(5),round(d,3),'NM +h',round(48*f,2))
        # Planar cross-check
        dv=one[1,:2]-POINT
        t=np.clip((p-POINT)@dv/(dv@dv),0,1)
        print('60 NM/deg',round(np.linalg.norm(p-POINT-dv*t)*60,3),'NM')
    # Break the date association without scrambling the five later days internally.
    z=slab(12)
    z=z[(z[:,7]==0)&(z[:,4]>0)]
    total=0
    fits=[]
    for year in range(20,42):
        for m in range(7,13):
            loc=z[(z[:,2]==m)&(z[:,3]==year)]
            if len(loc)==0:
                continue
            for offset in range(1,26):
                end=loc[(loc[:,4]>=offset+2)&(loc[:,4]<=offset+6)]
                if len(np.unique(end[:,4]))<5:
                    continue
                seed=anchor.copy()
                seed[4]=offset
                total+=1
                for seq in chains(seed,end,range(offset+2,offset+7)):
                    fit=np.polyfit(seq[1:,4],seq[1:,:2],1)
                    err=float(inv(fit[0]*offset+fit[1],POINT)[0])
                    fits.append((year,m,offset,round(err,2)))
    print('Other date windows, same start point, file 12, five days populated',total-1)
    print('Fits including study window (year, month, anchor day code, backcast miss NM)',fits)


if __name__=='__main__':
    main()
