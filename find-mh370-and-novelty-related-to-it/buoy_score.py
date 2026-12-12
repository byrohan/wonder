"""Aggregate repeated 15-day buoy hindcasts without tripling some track weights."""
import numpy as np
import pandas as pd
from sources import OUT
from geo import write_csv

def paired(d):
    # Require all ten predictions in a matched window, within direction.
    p=d.pivot(index=['ID','start','state','direction','stationary_km'],
              columns=['model','case'],values='error_km').dropna()
    rows=[]
    for state in ['undrogued','drogued']:
        for direction in ['forward','backward']:
            part=p.xs((state,direction),level=['state','direction'])
            means=part.groupby(level='ID').mean()
            baseline=part.index.to_frame(index=False).groupby('ID').stationary_km.mean().loc[means.index]
            rng=np.random.default_rng(3700308)
            draw=rng.integers(len(means),size=(10000,len(means)))
            for model,case in means.columns:
                err=means[model,case].values
                gains=baseline.values-err
                bounds=np.quantile(gains[draw].mean(axis=1),[.025,.975])
                rows.append(dict(state=state,direction=direction,model=model,case=case,
                    windows=len(part),ids=len(means),mean_km=round(err.mean(),2),
                    stationary_km=round(baseline.mean(),2),beat_zero=int(np.sum(gains>0)),
                    within50=int(np.sum(part[model,case]<=50)),
                    within100=int(np.sum(part[model,case]<=100)),
                    mean_gain_km=round(gains.mean(),2),resample025=round(bounds[0],2),resample975=round(bounds[1],2)))
    return rows

if __name__=='__main__':
    d=pd.read_csv(OUT/'validation_tracks.csv',dtype={'ID':str})
    r=paired(d)
    write_csv('buoy_score.csv',r)
    for state in ['drogued','undrogued']:
        v=pd.DataFrame(r)
        print(v[(v.state==state)&(v.direction=='forward')].sort_values('mean_km').head(4).to_string(index=False))
