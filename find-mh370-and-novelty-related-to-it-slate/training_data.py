"""A regional comparison sample outside the 2014 target season."""
from acquire import *
import numpy as np
from fields import ocean


def control_inputs():
    dates=np.arange('2011-08-07','2017-10-18',dtype='datetime64[D]')
    digest=ocean('glob',dates,(15,),'long')
    (R/'long.sha256').write_text(digest+'\n')
    base='https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?ID,time,latitude,longitude,drogue_lost_date'
    with (R/'gdp_hashes.csv').open('w') as f:
        print('year,bytes,sha256',file=f)
        for yr in range(2011,2018):
            a=max(str(yr)+'-01-01','2011-08-10')
            b=min(str(yr)+'-12-31','2017-10-15')
            url=base+f'&time>={a}T00:00:00Z&time<={b}T18:00:00Z&latitude>=-37&latitude<=-15&longitude>=69&longitude<=110'
            raw=fetch(f'gdp{yr}.csv',url,delay=3)
            assert raw.startswith(b'ID,time,latitude,longitude,drogue_lost_date')
            print(yr,len(raw),sha(raw),flush=True)
            print(yr,len(raw),sha(raw),sep=',',file=f,flush=True)


if __name__=='__main__':
    control_inputs()
