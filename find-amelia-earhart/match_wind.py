"""Weather-conditioned pilot for R35, deliberately an early-year subsample.

Only reanalysis winds, not drift outcomes, are used to rank candidates.
The primary ranking holds locations fixed throughout each comparison.
"""
from pathlib import Path
import csv
import argparse
import numpy as np
from search_weather import (at,SEC,SAMPLE,SITES,END,definition,
                            observed,interp,describe)
from drifters import Region
from analogue import shares
from search_leeway import winds,trajectory


def discrepancy(ref,trial):
    v=trial-ref
    return np.sqrt((v*v).sum(axis=-1).mean()),np.linalg.norm(v.mean(axis=0))


def results(s,records):
    print(s,len(records),'complete wind pairs, by comparison')
    n=len(records)
    k=int(np.ceil(n/3))
    for name in ('rms','average','moving','vs_lex'):
        ordered=sorted(records,key=lambda x:(x[name],x['uid']))
        def values(g):
            return [len(g),len(set(r['year'] for r in g)),
                    round(float(np.median([x[name] for x in g])),2),
                    sum(int(r['plain']>=90) for r in g),sum(int(r['lee3']>=90) for r in g)]
        print(name,'n/years/median distance kt/plain count/3% LEX count',
              values(ordered),values(ordered[:k]),values(ordered[k:]),
              'plain >=90 ranks',[j+1 for j,r in enumerate(ordered) if r['plain']>=90])


def run(cut=2007):
    z=Region()
    t,wx,_=observed('LEX')
    meta={}
    for s in SAMPLE:
        valid=[w for w in z.select(s) if not w.reason and w.drogue==1]
        for w in valid:
            if w.year<=cut:
                meta.setdefault(w.year,[]).append((s,w))
    samples={s:[] for s in SAMPLE}
    shape={s:winds(s)['LEX'] for s in SAMPLE}
    for y,group in sorted(meta.items()):
        print(y,len(group),flush=True)
        for s,w in group:
            start=definition(s)[1]
            ts=np.arange(0,END-start+1.e-8,3.)
            # Historical target at the fixed gap centroid, evaluated only in its
            # actual UTC interval. Modern 3-hour sequence starts at the buoy time.
            old=at(SEC+(start+ts)*3600,SITES[s])
            now=at(w.time+ts*3600,w.xy,y)
            along=at(w.time+ts*3600,w.xy+w.offset(ts),y)
            lex=interp(start+ts,t,wx)
            rms,mean=discrepancy(old,now)
            values=dict(site=s,year=y,uid=w.uid,epoch=w.time,hours=ts[-1],
                        rms=rms,average=mean,moving=discrepancy(old,along)[0],
                        vs_lex=discrepancy(lex,now)[0],plain=shares(s,w)[1],
                        lee3=trajectory(s,w,'LEX',shape[s],.03))
            samples[s].append(values)
    out=Path(f'out/match-{cut}.csv')
    out.parent.mkdir(exist_ok=True)
    with out.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(samples['east'][0]))
        wr.writeheader()
        for s,records in samples.items():
            wr.writerows(records)
            results(s,records)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--through',type=int,default=2007,choices=range(1999,2016))
    run(p.parse_args().through)
