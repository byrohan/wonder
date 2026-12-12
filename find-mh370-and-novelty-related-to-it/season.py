"""Count near passages, first entries and attrition by release strip and year."""
from datetime import date
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse
import time
import numpy as np
import pandas as pd
from sources import OUT,DATA
from passage import PARAM,LABELS,YEARS,DAYS,origins,load,simulate,fields,METRICS

CACHE=DATA/'passage_batches'
SIZE=1024
BATCHES=16
CONFIG={
  'base':dict(step=6,walk=9.26,subnoise=2),
  'fine':dict(step=3,walk=9.26,subnoise=1),
  'wide':dict(step=6,walk=18.52,subnoise=2),
  'narrow':dict(step=6,walk=4.63,subnoise=2),
  'centre':dict(step=6,walk=9.26,subnoise=2),
  'midnight':dict(step=6,walk=9.26,subnoise=2,offset=0.),
}

def summarize(z,n=SIZE):
    m={k:v.reshape(len(LABELS),n) for k,v in zip(METRICS,z.T)}
    s=m['status']
    event=dict(complete=s==0,exit_box=s==1,masked=s==2,
               active400=m['days']>=400,west60=m['west60']>0,
               west_16_26=(m['west60']>0)&(m['latitude60']>=-26)&(m['latitude60']<=-16))
    for key in ['r50','r100','r200','r300','north10','north5','south5','south10']:
        first,last=m[key+'_first'],m[key+'_last']
        event[key+'_ever']=first>0
        event[key+'_late']=last>=400
        if key[0]=='r':
            event[key+'_entry400']=first>=400
            event[key+'_entry450']=first>=450
            event[key+'_entry478']=first>=478
            event[key+'_late450']=last>=450
            event[key+'_late478']=last>=478
    for k in range(0,500,50):
        event['day'+str(k)]=(m['r200_first']>=k)&(m['r200_first']<(k+50 if k<450 else DAYS+1))
    return pd.DataFrame({'strip':LABELS,'n':n,**{k:v.sum(axis=1) for k,v in event.items()}})

def batch(config,model,year,b):
    path=CACHE/f'{config}_{model}_{year}_{b}.csv'
    if path.exists():
        return path
    pts=origins(SIZE,18370+b,0 if config=='centre' else 20)
    start=time.monotonic()
    z=simulate(pts,date(year,3,8),model,seed=508370+b,**CONFIG[config])
    data=summarize(z)
    data.insert(0,'batch',b)
    data.insert(0,'year',year)
    data.insert(0,'model',model)
    data.insert(0,'config',config)
    data.to_csv(path.with_suffix('.part'),index=False)
    path.with_suffix('.part').replace(path)
    print(config,model,year,b,'elapsed',round(time.monotonic()-start,1),
          'entries after day 400',int(data.r200_entry400.sum()),flush=True)
    return path

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--stage',choices=['surface','deep','both','stress'],default='both')
    p.add_argument('--batches',type=int,default=BATCHES)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    # Resolve public layer and compile the C++ kernel before starting workers.
    CACHE.mkdir(exist_ok=True)
    load()
    origins(1)
    configs=['base']
    models=[m for m,(z,*_) in PARAM.items() if args.stage=='both' or
           (args.stage=='surface' and z==0) or (args.stage=='deep' and z==15)]
    if args.stage=='stress':
        models=['left20','left10']
        configs=[k for k in CONFIG if k!='base']
    for z in {PARAM[m][0] for m in models}:
        fields(z)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(batch,c,m,y,b) for b in range(args.batches) for c in configs
              for m in models for y in [2014,2012,2013,2015,2016]]
        for job in as_completed(jobs):
            job.result()

if __name__=='__main__':
    main()
