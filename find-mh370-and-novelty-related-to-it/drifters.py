"""NOAA/AOML GDP six-hourly quality-controlled positions for external checks."""
from sources import retrieve,digest
import pandas as pd
URL=("https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?"
     "ID,WMO,time,latitude,longitude,ve,vn,drogue_lost_date,end_date,typedeath"
     "&time>=2014-02-28T00:00:00Z&time<=2014-05-01T00:00:00Z"
     "&latitude>=-50&latitude<=-11&longitude>=77&longitude<=119")

def observed():
    p=retrieve(URL,'gdp.csv')
    frame=pd.read_csv(p,skiprows=[1],dtype={'ID':str})
    for k in ['time','drogue_lost_date','end_date']:
        frame[k]=pd.to_datetime(frame[k],utc=True).dt.tz_localize(None)
    assert not frame.duplicated(['ID','time']).any()
    return frame.sort_values(['ID','time'])

if __name__=="__main__":
    df=observed()
    print('positions',len(df),'drifters',df.ID.nunique())
    print(df.drogue_lost_date.min(),df.drogue_lost_date.isna().sum(),(df.drogue_lost_date==df.end_date).sum())
