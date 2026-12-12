"""15-day forward and backward tests on observed Indian Ocean GDP tracks."""
import argparse
from datetime import timedelta
import numpy as np
import pandas as pd
from drifters import observed
from transport import BASE,Velocity,integrate,MODELS,CASES,distance,displacement
from geo import write_csv

DATES=['2014-03-08','2014-03-25','2014-04-10']

def matched(df,day):
    start=pd.Timestamp(day)
    end=start+pd.Timedelta(days=15)
    t0=(start.date()-BASE).days*24
    a=df[(df.time==start)&df.longitude.between(79,116)&df.latitude.between(-45,-20)].set_index("ID")
    b=df[df.time==end].set_index("ID")
    m=a.index.intersection(b.index)
    a,b=a.loc[m],b.loc[m]
    loss=a.drogue_lost_date
    status=np.select([loss==pd.Timestamp("1970-01-01"),loss.isna()|(loss>end),loss<=start],
                     ["change","drogued","undrogued"],default="change")
    stable=status!="change"
    cols=['longitude','latitude']
    return t0,a[cols].values[stable],b[cols].values[stable],status[stable],m[stable].values

def test_window(df,day):
    t,a,b,states,ids=matched(df,day)
    zero=distance(a,b)
    print(day,len(a),"starts; closest to reference",round(distance(a,[92.8,-35.6]).min(),2),"km")
    rows=[]
    for direction in ['forward','backward']:
        p,q,t1,t2=(a,b,t,t+360) if direction=='forward' else (b,a,t+360,t)
        for model in MODELS:
            for case in CASES:
                vel=Velocity(model,case)
                guess=integrate(vel,p,t1,t2)
                err=displacement(q,guess)
                for i,(dx,dy) in enumerate(err):
                    rows.append(dict(start=day,ID=ids[i],state=states[i],direction=direction,
                                     model=model,case=case,error_km=np.hypot(dx,dy),
                                     east_km=dx,north_km=dy,stationary_km=zero[i]))
    return pd.DataFrame(rows)

def summary(data):
    results=[]
    for keys,t in data.groupby(["start","state","direction","model","case"],sort=False):
        errors=t.error_km.dropna()
        results.append(dict(zip(["start","state","direction","model","case"],keys))|
                       dict(n=len(errors),missing=len(t)-len(errors),median_km=round(errors.median(),2),
                            rms_km=round(np.sqrt(np.mean(errors**2)),2),
                            zero_median_km=round(t.loc[errors.index,"stationary_km"].median(),2),
                            beat_zero=int((errors<t.loc[errors.index,"stationary_km"]).sum())))
    return results

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--march8",action="store_true")
    args=ap.parse_args()
    obs=observed()
    dates=DATES[:1] if args.march8 else DATES
    data=pd.concat([test_window(obs,d) for d in dates],ignore_index=True)
    fn='march8' if args.march8 else 'validation'
    write_csv(fn+'.csv',summary(data))
    # One paired set per drifter; matched comparisons exclude any failed path.
    data.round(4).to_csv('results/'+fn+'_tracks.csv',index=False)
    print(data[data['direction']=='forward'].groupby(['start','state','model','case']).error_km.median().unstack().round(1))
    print("Unscored",int(data.error_km.isna().sum()),'of',len(data),"IDs",data.ID.nunique())

if __name__=="__main__":
    main()
