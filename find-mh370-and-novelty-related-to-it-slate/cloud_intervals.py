"""Intervals for numerical sampling alone, conditional on settings and selection."""
from pathlib import Path
import pandas as pd
from scipy.stats import beta
R=Path('results')
a=pd.read_csv(R/'cloud_confirm.csv')
z=a[['glob_e','glob_w','g12_e','g12_w']]
n=int(a.n.iloc[0])
p=.05/(2*z.size)
assert (z>0).all().all() and (z<n).all().all()
a['lo']=beta.ppf(p,z,n-z+1).min(1)
a['hi']=beta.ppf(1-p,z+1,n-z).min(1)
fields=['depth','rms_km','law','region']
t=a[fields+['shift_km','validation','lo','hi']].merge(
    a[a.shift_km==0][fields+['lo','hi']],on=fields,suffixes=('','_actual'),validate='many_to_one')
t['clear']=((t.lo>t.hi_actual).astype(int)-(t.hi<t.lo_actual).astype(int))
t.to_csv(R/'cloud_intervals.csv',index=False,float_format='%.8f')
print(t.groupby(['region','shift_km']).clear.value_counts().unstack(fill_value=0))
