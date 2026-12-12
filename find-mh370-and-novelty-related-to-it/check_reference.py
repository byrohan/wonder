"""Independent interpolation and fit checks for the empirical drogue reference."""
from datetime import date
import numpy as np
import pandas as pd
from current_reference import observations,fit,MODELS
from check_passage import scipy_model,integrate,distance,START
from passage import origins,simulate,PARAM,FIRST
from sources import OUT

def audit():
    coefficients,score=fit(pd.read_csv(OUT/'drifter_crossproducts.csv',dtype={'ID':str}))
    f=observations()
    year=pd.DatetimeIndex(pd.Timestamp(FIRST)+pd.to_timedelta(f.day,unit='D')).year
    holdout=year.isin([2014,2015])
    ids=f.ID[holdout].unique()
    tr=f[~holdout&~f.ID.isin(ids)]
    te=f[holdout]
    for z in (0,15):
        # OLS on stacked real and imaginary components using a two-column design.
        w=tr.wind.to_numpy()
        design=np.vstack([np.column_stack([w.real,-w.imag]),np.column_stack([w.imag,w.real])])
        r=(tr.obs-tr['u'+str(z)]).to_numpy()
        coef=np.linalg.lstsq(design,np.r_[r.real,r.imag],rcond=None)[0]
        adj=complex(*coef)
        assert abs(adj-coefficients[z])<1.e-11
        err=te.obs-te['u'+str(z)]-adj*te.wind
        direct=np.sqrt(np.mean(abs(err)**2))
        saved=score[(score.split=='holdout')&(score.depth==z)].adjusted_rms_ms.iloc[0]
        assert abs(direct-saved)<1.e-10
        print('depth',z,'coefficient',adj,'held out RMS',direct)
    x=origins(4)
    first=date(2014,3,8)
    for m in MODELS:
        f=coefficients[PARAM[m][0]]
        z=simulate(x,first,m,duration=15,walk=0,slip=f)
        v=scipy_model(first,m,15,slip=f)
        q=integrate(v,x,START,360+START,hours=6)
        delta=1000*distance(z[:,:2],q)
        print(m,'worst 15-day difference in m',delta.max())
        assert np.all(z[:,3]==0) and delta.max()<.001

if __name__=='__main__':
    audit()
