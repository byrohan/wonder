"""Test survey and radio assumptions against the same feedback policies."""
import argparse,csv
import numpy as np
from correction_report import load,maps
from skyreport import sweep
from coverage import run
from orbits import LO

ORDINARY=['open','zero','drift','fixwind','damped','shared','fresh','hourly','partial','toward']


def test(out):
    keys,ids,v,g,cols=raw=load('feedback')
    a=sweep(maps(*raw)[0])
    groups={}
    for j,key in enumerate(ids):
        fix,mode,policy,filter=key.split('_')
        if policy not in ORDINARY:continue
        for group in ['all']+(['regional'] if mode!='carry' else []):
            for condition in [filter,'survey'] if filter in ['basic','weakChart','noSurvey'] else [filter]:
                groups.setdefault(group+'_'+condition,[]).append(j)
    part=[]
    for b in [slice(0,2),slice(2,None)]:
        part.append(sweep(maps(keys,ids,v[b],g[b],cols)[0]))
    rows=[]
    for group,ix in groups.items():
        for count in [1,2,3]:
            r=run(ids,groups,a,group,20,count)
            ret=run(ids,groups,part[0],group,20,count)
            pos=np.array(ret['choice'])
            i,j=((pos-LO-10)//2).T
            w=part[1][ix][:,i,j].sum(1)
            rows.append([group,len(ix),count,r['efficiency'],*r['limits'],
                     *np.array(r['choice']).ravel(),*(['']*(6-count*2)),
                     *pos.ravel(),*(['']*(6-count*2)),w.min(),w.max()])
    if out:
        with open(out,'w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['group','models','count','efficiency','min','max','s1','b1','s2','b2','s3','b3',
                  'trainS1','trainB1','trainS2','trainB2','trainS3','trainB3','holdMin','holdMax'])
            w.writerows(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    test(p.parse_args().csv)
