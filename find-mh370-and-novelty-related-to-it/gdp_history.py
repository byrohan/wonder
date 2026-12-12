"""Acquire GDP positions for season-matched forecast evaluation, six annual files."""
from sources import retrieve,digest
from geo import write_csv
import pandas as pd

ENDPOINT='https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?'

def get_year(year):
    assert 2012<=year<=2017
    u=(ENDPOINT+'ID,time,latitude,longitude,drogue_lost_date'
       +f'&time>={year}-01-01T00:00:00Z&time<={year}-12-31T18:00:00Z'
       +'&latitude>=-54&latitude<=-2&longitude>=40&longitude<=116')
    return retrieve(u,f'gdp/year{year}.csv',size_limit=90_000_000)

def subset(y):
    path=get_year(y)
    f=pd.read_csv(path,skiprows=[1],dtype={'ID':str})
    f=f[f.time.str.endswith('T00:00:00Z')].copy()
    for k in ['time','drogue_lost_date']:
        f[k]=pd.to_datetime(f[k],utc=True).dt.tz_localize(None)
    assert len(f) and not f.duplicated(['ID','time']).any()
    return f

if __name__=='__main__':
    records=[]
    for y in [2014,2015,2012,2013,2016,2017]:
        f=subset(y)
        row=dict(year=y,instruments=f.ID.nunique(),daily_positions=len(f),sha256=digest(get_year(y)))
        records.append(row)
        print(row,flush=True)
    write_csv('year_inputs.csv',records)
