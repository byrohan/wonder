"""Identify strong contacts with scope for a second, opposing view.

Public metadata only for raw coverage. Chords are planning proxies, not
evidence of reception at the echogram, depth or even of a straight tow.
Images, references and research terms from waitt.py and raw.py.
"""
from pathlib import Path
from dataclasses import dataclass
import argparse,time
import hashlib
import numpy as np
import xml.etree.ElementTree as ET
from scipy.spatial import cKDTree
from waitt import inventory,ordered,CAT,grab
from snippets import scores
from raw import ROOT,UTM


@dataclass
class Survey:
    uid:np.ndarray
    start:np.ndarray
    stop:np.ndarray
    t:np.ndarray
    event:np.ndarray
    cruise:np.ndarray
    name:np.ndarray
    size:np.ndarray


def survey():
    meta=[]
    ROOT.mkdir(exist_ok=True,parents=True)
    for i in [14326,14327]:
        p=ROOT/f'{i}.xml'
        if not p.exists():
            grab(p,CAT+str(i),40000000)
            time.sleep(10)
        d=ET.parse(p)
        assert d.find('data_set/license').get('id')=='CC BY-NC-SA 3.0'
        for a in d.findall('.//file'):
            assert a.findtext('file_info/access')=='PUBLIC'
            assert a.findtext('file_info/file_format')=='JSF'
            g=a.find('metadata')
            h=g.find('related_events/event')
            pt=[g.find(k) for k in ['start','stop']]
            m=tuple(float(x.get(k) or 'nan') for x in pt for k in ('lon','lat'))
            z=tuple(x.get('date') for x in pt)
            meta.append((int(a.get('data_uid')),*m,*z,h.get('name') if h is not None else 'unknown',
                         a.get('entry_id'),a.findtext('file_info/file_name'),int(a.find('file_info').get('data_file_size'))))
    meta.sort()
    sig=hashlib.sha256(repr(meta).encode()).hexdigest()
    print('metadata rows',len(meta),'sha',sig)
    uid,x,y,q,r,t,h,ev,cr,nm,size=map(np.array,zip(*meta))
    t=t.astype('datetime64[s]')
    dt=(h.astype('datetime64[s]')-t)/np.timedelta64(1,'s')
    keep=(x>=-178)&(x<=-175)&(q>=-178)&(q<=-175)&(y>=-1)&(y<=2.5)&(r>=-1)&(r<=2.5)&(dt>=1)&(dt<=900)
    ab=np.column_stack(UTM.transform(x[keep],y[keep]))
    cd=np.column_stack(UTM.transform(q[keep],r[keep]))
    distance=np.linalg.norm(cd-ab,axis=1)
    ok=distance<=dt[keep]*3.5
    print('regional, viable incl stationary, moving',sum(keep),sum(ok),sum(ok&(distance>0)))
    ok&=(distance>0)
    return Survey(uid[keep][ok],ab[ok],cd[ok],t[keep][ok],ev[keep][ok],
                  cr[keep][ok],nm[keep][ok],size[keep][ok])


def centres(count,threshold=20,gap=100):
    g=inventory()
    cand=scores(count,'contrast')
    cand=cand[cand[:,3]>=threshold]
    z=np.array([g[int(i)].locate(r,c) for i,r,c,*_ in cand])
    tree=cKDTree(z)
    keep=np.ones(len(z),bool)
    for j in range(len(z)):
        if keep[j]:
            keep[tree.query_ball_point(z[j],gap)]=False
            keep[j]=True
    print('blocks before and after',len(z),sum(keep),'count',count,'minimum',threshold,'gap',gap)
    return cand[keep,:4],z[keep]


def choose(s,z,low=160,high=480,end=120,angle=150,days=False):
    p=(s.stop+s.start)/2.
    vec=s.stop-s.start
    size=np.linalg.norm(vec,axis=1)
    forward=vec/size[:,None]
    # Counterclockwise rotation by 90° from easting/northing motion.
    left=forward[:,::-1]*[-1,1]
    tree=cKDTree(p)
    candidates=tree.query_ball_point(z,np.hypot(size.max()/2,high)+1.)
    n=np.zeros((len(z),3),int)
    for i,(loc,group) in enumerate(zip(z,candidates)):
        if not group:continue
        ids=np.asarray(group)
        a=loc-s.start[ids]
        u=(a*forward[ids]).sum(1)
        b=(a*left[ids]).sum(1)
        margin=np.minimum(u,size[ids]-u)
        good=(abs(b)>=low)&(abs(b)<=high)&(margin>=end)
        count=good.sum()
        n[i,0]=count
        if count<2:continue
        ids=ids[good]
        normals=left[ids]*np.sign(b[good])[:,None]
        j,k=np.triu_indices(count,1)
        paired=np.clip((normals[j]*normals[k]).sum(1),-1.,1.)
        difference=np.degrees(np.arccos(paired))
        lag=abs(s.t[ids[j]]-s.t[ids[k]])/np.timedelta64(1,'h')
        quality=np.minimum(margin-end,np.minimum(abs(b)-low,high-abs(b)))[good]
        cushion=np.minimum(quality[j],quality[k])
        if days:
            valid=(lag>=12)&(s.event[ids[j]]!=s.event[ids[k]])
        else:valid=np.ones(len(j),bool)
        n[i,1]=sum(valid)
        ok=valid&(difference>=angle)
        n[i,2]=sum(ok)
        if not ok.any():continue
        t=np.argmax(np.where(ok,cushion,-1.))
        out=[i,int(count),n[i,2],float(difference[t]),float(lag[t]),float(cushion[t])]
        for k0 in [j[t],k[t]]:
            index=ids[k0]
            out.extend([int(s.uid[index]),float(b[good][k0]),float(margin[good][k0])])
        yield out
    yield n


def report(s,cand,z):
    hits=[]
    for lo,hi,end,angle,days in [(160,480,120,150,False),(160,480,120,150,True),
                                      (200,440,160,150,False),(240,400,200,150,False),
                                      (160,480,120,60,False),(100,520,100,150,False)]:
        *rows,n=choose(s,z,lo,hi,end,angle,days)
        print('screen',lo,hi,end,angle,days,'at least one / pair / angle',*(n>0).sum(0))
        if (lo,hi,end,angle)==(160,480,120,150) and not days:
            hits=rows
            print('UID r c score rank, looks opposing-pairs angle hours margin, UID signed-cross along-end twice')
            for row in rows[:12]:
                j=row[0]
                print('hit',*map(int,cand[j,:3]),round(cand[j,3],2),j+1,np.round(row[1:],2).tolist())
    return hits


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--research',action='store_true',required=True)
    p.add_argument('--count',type=int,default=23)
    p.add_argument('--threshold',type=float,default=20)
    a=p.parse_args()
    s=survey()
    cand,z=centres(a.count,a.threshold)
    hits=report(s,cand,z)
    for q,r,c in [(318979,1525,9964),(318985,1736,4693)]:
        place=np.array(inventory()[q].locate(r,c))
        print('control',q,r,c,place.round(2))
        print(list(choose(s,place[None])))
